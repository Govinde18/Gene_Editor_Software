"""Sequence viewer: lazily-rendered, editable, annotated sequence text.

Design
------
* The canvas derives from QAbstractScrollArea and paints only the lines that
  are currently visible, so a 200 kb plasmid scrolls as smoothly as a 2 kb one.
* Each rendered line is cached as a QPixmap. On an edit at base *p*, only the
  cache entries for lines at or after *p* are dropped.
* Edit mode (✎ Edit): typing A/T/G/C/N inserts at the caret, Backspace / Delete
  remove bases (or the selection). All edits go through core.do(Command) so
  they are undoable and features/primers shift automatically.
* Annotations per line: enzyme cut marks (top), forward primers (top),
  reverse primers (bottom), feature bars with names (bottom), optional
  complement strand.
"""

from __future__ import annotations
import math
from bisect import bisect_left,bisect_right
from typing import Optional

from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QSpinBox, QPushButton,
    QAbstractScrollArea, QLineEdit, QToolButton, QApplication, QSizePolicy,
    QMenu, QInputDialog, QFrame, QSplitter, QComboBox, QFileDialog, QMessageBox,
)
from PySide6.QtGui import (
    QPainter, QColor, QFont, QFontMetrics, QPixmap, QPen, QBrush, QKeyEvent,
    QMouseEvent, QAction, QActionGroup, QPainterPath, QKeySequence,
)
from PySide6.QtCore import Qt, Signal, QTimer, QRect, QRectF, QPoint, QPointF, QSize, QVariantAnimation, QEasingCurve,QEvent

import ui.theme as theme
from core.commands import InsertCommand, DeleteCommand, ReplaceCommand
from core.sequence import clean_sequence, COMPLEMENT


BASES_PER_LINE = 60
GROUP_SIZE = 10
LARGE_SEQ = 20_000
MAX_LINE_IMAGE_BYTES=8*1024*1024
MAX_SEQUENCE_CACHE_BYTES=64*1024*1024


def _primer_fwd_color():
    return theme.c("primer_fwd")


def _primer_rev_color():
    return theme.c("primer_rev")


class _SeqCanvas(QAbstractScrollArea):
    line_width_changed = Signal(object)
    selection_changed = Signal(int, int)       # start, end (0-based, exclusive)
    caret_moved = Signal(int)
    edit_mode_changed = Signal(bool)
    selection_parts_changed = Signal(object)
    feature_selected = Signal(object)
    feature_activated = Signal(object)
    primer_activated = Signal(object)
    primer_selected = Signal(object)
    selection_notice = Signal(str)
    enzyme_review_cut = Signal(int)
    edit_requested = Signal(str,bool,int,int)
    focus_region_changed = Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._focus_region=None;self._focus_lines=[];self._focus_line_set=set();self._focus_source=None
        self._selection_focus=None
        self._fixed_width = None
        self._group_bases = True
        self._show_base_colors = False
        self._show_translations = True
        self._show_orfs = False
        self._translation_frames = set()
        self._visible_frames=set()
        self._auto_frame=True
        self._orf_only=False
        self._orf_require_start=True
        self._color_mode="Nucleotide Colors"
        self._display_primers=[]
        self._three_letter = False
        self._orf_min_length = 75
        self._genetic_code=1
        self._alternative_starts=False
        self.translation_warnings=[]
        self._coding_tracks = []
        self._coding_lanes = []
        self._orfs = []
        self._bases_per_line = BASES_PER_LINE
        self._enzyme_label_layout = {}
        self._enzyme_label_lefts={};self._enzyme_label_details={}
        self._enzyme_label_overflow={};self._enzyme_marks_by_line={}
        self._primer_rows = {}
        self._fwd_rows = 0
        self._rev_rows = 0
        self._primer_bottom_height = 0
        self.core = None
        self._inspection_enabled=False
        self.sequence = None
        self._caret = 0
        self._anchor: Optional[int] = None
        self._sel: tuple[int, int] | None = None
        self._selection_parts=[]
        self._protein_selection=None
        self._protein_anchor=None
        self._protein_drag=False
        self._protein_records_cache={}
        self._protein_centres={}
        self._protein_spatial_indices={}
        self._active_feature=None
        self._active_primer=None
        self._active_primer_site=None
        self._primer_focus_requested=False
        self._primer_reveal_timer=QTimer(self);self._primer_reveal_timer.setSingleShot(True)
        self._primer_reveal_timer.timeout.connect(self.reveal_primer)
        self._edit_mode = False
        self._show_complement = True
        self._show_features = True
        self._show_enzymes = True
        self._show_primers = True
        self._enzyme_sites: list = []          # CutSite list
        self._highlight: tuple[int, int] | None = None
        self._find_hits: list[tuple[int, int]] = []
        self._feature_rows = 1
        self._flash: Optional[int] = None
        self._flash_alpha = 1.0
        self._flash_animation = QVariantAnimation(self)
        from ui import motion
        self._flash_animation.setDuration(motion.duration('sequence_hint'))
        self._flash_animation.setStartValue(1.0)
        self._flash_animation.setEndValue(0.0)
        self._flash_animation.setEasingCurve(QEasingCurve.OutCubic)
        self._flash_animation.valueChanged.connect(self._fade_flash)
        self._flash_animation.finished.connect(self._clear_flash)
        self._flash_deadline=QTimer(self);self._flash_deadline.setSingleShot(True)
        self._flash_deadline.timeout.connect(self._expire_flash)
        motion.subscribe(self._on_motion_changed)
        self._font = theme.mono_font(12)
        self._small_font = theme.mono_font(8)
        self._label_font = theme.ui_font(9)
        self._metrics()

        self._cache: dict[int, QPixmap] = {}
        self._cache_key = None
        self._loading = False
        self._dragging = False
        from ui.sequence_navigation import SelectionEdgeScroll
        self._edge_scroll=SelectionEdgeScroll(self)

        self._blink = True
        self._blink_timer = QTimer(self)
        self._blink_timer.setInterval(530)
        self._blink_timer.timeout.connect(self._toggle_blink)

        self.setFocusPolicy(Qt.StrongFocus)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
        self.viewport().setCursor(Qt.IBeamCursor)
        self.viewport().setMouseTracking(True)
        self.verticalScrollBar().valueChanged.connect(lambda _: self.viewport().update())
        self.verticalScrollBar().sliderPressed.connect(self._cancel_primer_reveal)
        self.horizontalScrollBar().sliderPressed.connect(self._cancel_primer_reveal)
        theme.subscribe(self._on_theme)

    # ------------------------------------------------------------------ #
    # Geometry
    # ------------------------------------------------------------------ #
    def _metrics(self):
        self._protein_metrics()
        fm = QFontMetrics(self._font)
        self._cw = fm.horizontalAdvance("G")
        self._ch = fm.height()
        self._ascent = fm.ascent()
        self._gutter = self._cw * (9 if self._group_bases else 5)
        self._left = self._gutter + self._cw
        self._recompute_line_height()

    def _protein_metrics(self):
        self._protein_font=theme.mono_font(max(7,round(self._font.pointSize()*.75)))
        fm=QFontMetrics(self._protein_font)
        self._protein_ascent=fm.ascent();self._protein_height=fm.height()+2
        self._protein_step=max(18,self._protein_height+2)
        self._protein_baseline=self._protein_ascent+1

    def _recompute_line_height(self):
        old_offsets=getattr(self,'_line_offsets',[0]);value=self.verticalScrollBar().value()
        anchor=max(0,min(len(old_offsets)-2,bisect_right(old_offsets,value)-1))
        relative=value-old_offsets[anchor] if len(old_offsets)>1 else 0
        self._enzyme_row_step=QFontMetrics(self._label_font).height()+3
        self._primer_row_step=QFontMetrics(self._label_font).height()+3*self._ch+14
        self._primer_label_height=QFontMetrics(self._label_font).height()
        rows = max((row + 1 for labels in self._enzyme_label_layout.values() for _, _, row in labels), default=0) if self._show_enzymes else 0
        ann_top = rows * self._enzyme_row_step + (self._fwd_rows * self._primer_row_step if self._show_primers else 0) + (10 if rows else 6)
        strands = 2 if self._show_complement else 1
        feats = (self._feature_rows * 13 + 2) if self._show_features else 0
        primer_bottom = self._rev_rows * self._primer_row_step + 4 if self._show_primers and self._rev_rows else 0
        self._primer_bottom_height = primer_bottom
        self._top_offset = ann_top
        self._coding_rows = max(self._coding_lanes,default=-1)+1 if self._show_translations else 0
        # Translated residues sit directly beneath the DNA, ahead of annotation bars.
        self._extra_y = ann_top + strands*self._ch + 6
        self._primer_bottom_y=self._extra_y+(self._coding_rows+len(self._visible_frames))*self._protein_step+2
        self._feature_y=self._primer_bottom_y+primer_bottom+3
        self._orf_y=self._feature_y+feats+8
        self._lh=self._orf_y+(90 if self._show_orfs else 0)+8
        from ui.sequence_line_layout import build_line_layouts
        self._line_layouts,self._line_offsets=build_line_layouts(self)
        self._pending_scroll_anchor=(anchor,relative)
        if hasattr(self,'_cache'):self._cache.clear()

    def line_geometry(self,line):
        return self._line_layouts[max(0,min(line,len(self._line_layouts)-1))]

    def set_focus_region(self,start=None,end=None):
        from core.focus_region import FocusRegion
        region=None if start is None else FocusRegion(start,end,len(self.sequence),self.sequence.is_circular)
        if region==self._focus_region:return
        self._focus_region=region;self._focus_source=self.sequence.seq if region else None
        if region and self._edit_mode:self.set_edit_mode(False)
        self._edge_scroll.stop();self._dragging=False
        self._recompute_line_height();self._update_scrollbars()
        if region:self.scroll_overview_to(region.ranges[0][0])
        self.viewport().update();self.focus_region_changed.emit(region);self._emit_selection()

    def line_is_focused(self,line):return self._focus_region is None or line in self._focus_line_set

    def visible_line_indices(self):
        first,last=self.visible_line_range()
        if self._focus_region is None:return range(first,last)
        return self._focus_lines[bisect_left(self._focus_lines,first):bisect_left(self._focus_lines,last)]

    def first_visible_line(self):
        return self.line_at_content_y(self.verticalScrollBar().value())

    def line_at_content_y(self,y):
        line=max(0,min(self.n_lines-1,bisect_right(self._line_offsets,y)-1))
        if self._focus_region is not None and self._focus_lines and line not in self._focus_line_set:
            index=min(len(self._focus_lines)-1,bisect_left(self._focus_lines,line));line=self._focus_lines[index]
        return line

    def line_at_view_y(self,y):
        return self.line_at_content_y(self.verticalScrollBar().value()+y)

    def line_view_y(self,line):
        return self._line_offsets[max(0,min(line,self.n_lines))]-self.verticalScrollBar().value()

    def visible_line_range(self):
        first=self.first_visible_line()
        last=min(self.n_lines,bisect_left(self._line_offsets,self.verticalScrollBar().value()+max(1,self.viewport().height())))
        return first,max(first+1,last) if self.n_lines else 0

    @property
    def n_lines(self) -> int:
        n = len(self.sequence.seq) if self.sequence else 0
        return max(1, math.ceil(n / self._bases_per_line)) if n else 0

    def _line_width(self) -> int:
        return self._x_for_index(self._bases_per_line-1)+self._cw+50

    def _update_scrollbars(self):
        vp_h = max(1, self.viewport().height())
        vs = self.verticalScrollBar()
        vs.setRange(0,max(0,self._line_offsets[-1]-vp_h))
        vs.setPageStep(vp_h)
        vs.setSingleStep(max(16,self._ch))
        anchor=getattr(self,'_pending_scroll_anchor',None)
        if anchor is not None and self.n_lines:
            line=min(anchor[0],self.n_lines-1);vs.setValue(self._line_offsets[line]+min(anchor[1],self.line_geometry(line).height-1))
        self._pending_scroll_anchor=None
        hs = self.horizontalScrollBar()
        hs.setRange(0, max(0, self._line_width() - self.viewport().width()))
        hs.setPageStep(self.viewport().width())

    def resizeEvent(self, e):
        super().resizeEvent(e)
        self._rewrap()
        if hasattr(self,'_ruler'):self._ruler.position()
        if self._primer_focus_requested:self._primer_reveal_timer.start(0)

    def _rewrap(self):
        old = self._bases_per_line
        anchor = self.first_visible_line() * old
        available = max(10, (self.viewport().width() - self._left - 50) // self._cw)
        self._bases_per_line = self._fixed_width or max(10, min(500, int(available / (1.1 if self._group_bases else 1)) // 10 * 10))
        if old != self._bases_per_line:
            self._cache.clear()
            self._layout_enzyme_labels()
            self._recompute_line_height()
        self._update_scrollbars()
        # A height-only resize (including a scrollbar appearing) must retain the
        # current pixel offset. Re-anchor by DNA base only after an actual rewrap.
        if old!=self._bases_per_line:self.verticalScrollBar().setValue(self._line_offsets[min(self.n_lines,anchor//self._bases_per_line)])

    # ------------------------------------------------------------------ #
    # Public API
    # ------------------------------------------------------------------ #
    def set_core(self, core):
        self.core = core

    def set_font_size(self, points):
        """Resize nucleotide lettering without changing the DNA or annotation selection."""
        if type(points) is not int or not 8 <= points <= 24:
            raise ValueError('Sequence font size must be an integer from 8 to 24 points')
        if self._font.pointSize() == points:return
        base=self.first_visible_line()*self._bases_per_line
        horizontal=self.horizontalScrollBar().value()/max(1,self._cw)
        self._font=theme.mono_font(points)
        self._protein_metrics()
        fm=QFontMetrics(self._font)
        self._cw=fm.horizontalAdvance('G');self._ch=fm.height();self._ascent=fm.ascent()
        self._gutter=self._cw*(9 if self._group_bases else 5);self._left=self._gutter+self._cw
        self._cache.clear();self._rewrap()
        self._layout_enzyme_labels();self._recompute_line_height();self._update_scrollbars()
        self.scroll_overview_to(base)
        self.horizontalScrollBar().setValue(round(horizontal*self._cw))
        self.viewport().update()
        if hasattr(self,'_ruler'):self._ruler.update()

    def set_base_groups(self,grouped):
        if type(grouped) is not bool:raise ValueError('Base grouping must be a boolean')
        if self._group_bases==grouped:return
        anchor=self.first_visible_line()*self._bases_per_line
        self._group_bases=grouped;self._metrics();self._rewrap();self._layout_enzyme_labels();self._recompute_line_height();self._update_scrollbars();self.scroll_overview_to(anchor)
        if hasattr(self,'_ruler'):self._ruler.update()

    def set_sequence(self, seq):
        self._edge_scroll.stop();self._dragging=False;self._protein_drag=False
        had_focus=self._focus_region is not None
        self._focus_region=None;self._focus_source=None
        self.sequence = seq
        self._caret = 0
        self._anchor = None
        self._sel = None
        self._clear_annotation_selection()
        self._highlight = None
        self._find_hits = []
        self._cache.clear()
        self._rebuild_tracks()
        self._layout_enzyme_labels()
        self._compute_feature_rows()
        self._recompute_line_height()
        self._update_scrollbars()
        self.verticalScrollBar().setValue(0)
        self.viewport().update()
        if hasattr(self,'_ruler'):self._ruler.update()
        if had_focus:self.focus_region_changed.emit(None)

    def sequence_edited(self, edit_pos: int | None = None):
        """Light refresh after an edit: drop cache for lines >= edit position."""
        if self._focus_region is not None and self._focus_source!=self.sequence.seq:self.set_focus_region()
        self._clear_annotation_selection()
        if edit_pos is None or self._show_orfs:
            self._cache.clear()
        else:
            first = max(0, edit_pos - 2) // self._bases_per_line
            for k in [k for k in self._cache if k >= first]:
                del self._cache[k]
        self._rebuild_tracks()
        self._layout_enzyme_labels()
        self._compute_feature_rows()
        self._recompute_line_height()
        self._update_scrollbars()
        n = len(self.sequence.seq) if self.sequence else 0
        self._caret = max(0, min(self._caret, n))
        if self._sel:
            self._sel = (min(self._sel[0], n), min(self._sel[1], n))
        self._emit_selection()

    def annotations_changed(self):
        self._cache.clear()
        self._rebuild_tracks()
        self._layout_enzyme_labels()
        self._compute_feature_rows()
        self._recompute_line_height()
        self._update_scrollbars()
        self.viewport().update()

    def set_enzyme_sites(self, sites: list):
        self._enzyme_sites = list(sites)
        self.annotations_changed()

    def set_options(self, complement=None, features=None, enzymes=None, primers=None, refresh=True):
        if complement is not None:
            self._show_complement = complement
        if features is not None:
            self._show_features = features
        if enzymes is not None:
            self._show_enzymes = enzymes
        if primers is not None:
            self._show_primers = primers
        if refresh:self.annotations_changed()

    def set_line_width(self, width=None):
        if width is not None and (type(width) is not int or not 10<=width<=1000):raise ValueError('Line width must be 10 to 1000 bases, or automatic')
        if width==self._fixed_width:return
        self._fixed_width = width
        self._rewrap()
        self.viewport().update()
        self.line_width_changed.emit(width)

    def set_extended_options(self, translations, orfs, frames, colors, three_letter, min_orf,table_id=1,alternative_starts=False,auto_frame=True,orf_only=False,require_start=True):
        from smart_tools.sequence_tracks import feature_translation_cells, find_orfs_top_coordinates
        self._show_translations, self._show_orfs = translations, orfs
        self._translation_frames, self._show_base_colors = set(frames), colors
        self._three_letter, self._orf_min_length = three_letter, min_orf
        self._genetic_code,self._alternative_starts=table_id,alternative_starts
        self._auto_frame=auto_frame
        self._orf_only=orf_only;self._orf_require_start=require_start
        self.annotations_changed()

    def _rebuild_tracks(self):
        from smart_tools.sequence_tracks import feature_translation_records, find_orfs_top_coordinates
        self.translation_warnings=[]
        self._orfs = find_orfs_top_coordinates(self.sequence.seq,self.sequence.is_circular,self._orf_min_length,self._genetic_code,self._alternative_starts,self._orf_require_start) if self.sequence is not None and self._show_orfs else []
        source=self.sequence
        if self._orf_only and source is not None:
            from core.features import Feature
            from core.sequence import Sequence
            features=[];n=len(source)
            for orf in self._orfs:
                parts=[[orf.start,min(orf.end,n)]]+([[0,orf.end-n]] if orf.end>n else [])
                if orf.strand<0:parts.reverse()
                feature=Feature(type="CDS" if self._orf_require_start else "mat_peptide",name=f"Predicted ORF {orf.strand*orf.frame:+}",start=orf.start,end=min(orf.end,n),strand=orf.strand,
                    parts=parts,color=theme.c("primer_fwd") if orf.strand>0 else theme.c("primer_rev"))
                feature._predicted_orf=True;features.append(feature)
            source=Sequence(seq=source.seq,features=features)
        raw=feature_translation_records(source,self._genetic_code,self.translation_warnings) if source is not None and self._show_translations else []
        self._coding_tracks=[(feature,{positions[1]:amino for amino,positions in records}) for feature,records in raw]
        self._protein_records_cache={}
        self._protein_centres={}
        self._protein_spatial_indices={}
        for feature,cells in raw:
            records=[(positions[1],amino,positions) for amino,positions in cells]
            spatial=sorted((record[0],index) for index,record in enumerate(records));key=('cds',id(feature))
            self._protein_records_cache[key]=(records,{centre:index for centre,index in spatial},feature.strand)
            self._protein_centres[key]=[centre for centre,index in spatial]
            self._protein_spatial_indices[key]=[index for centre,index in spatial]
        self._coding_tracks.sort(key=lambda track:min(track[1],default=track[0].start))
        self._visible_frames=set(self._translation_frames)
        if self._auto_frame and self.sequence is not None and len(self.sequence)>0 and not self._visible_frames:
            self._visible_frames={1}
        self._coding_lanes=[];lane_ends=[]
        for feature,cells in self._coding_tracks:
            left=min(cells,default=feature.start);right=max(cells,default=feature.end)+1
            lane=next((index for index,end in enumerate(lane_ends) if end<=left),len(lane_ends))
            if lane==len(lane_ends):lane_ends.append(right)
            else:lane_ends[lane]=right
            self._coding_lanes.append(lane)
        if self._protein_selection:
            key=self._protein_selection[0]
            if (key[0]=="cds" and key not in self._protein_records_cache) or (key[0]=="frame" and key[1] not in self._visible_frames):
                self._protein_selection=None;self._protein_anchor=None;self._protein_drag=False

    def set_edit_mode(self, on: bool):
        if on and self._focus_region is not None:self.set_focus_region()
        self._edit_mode = bool(on) and self.core is not None
        if self._edit_mode:
            self._blink_timer.start()
            self.setFocus()
        else:
            self._blink_timer.stop()
        self.edit_mode_changed.emit(self._edit_mode)
        self.viewport().update()

    def is_edit_mode(self) -> bool:
        return self._edit_mode

    def selection(self) -> tuple[int, int] | None:
        if self._sel and self._sel[1] > self._sel[0]:
            if self._selection_focus is not None and not self._selection_parts:
                parts=self._selection_focus.intersections(*self._sel)
                return parts[0] if len(parts)==1 else None
            return self._sel
        return None

    def selected_text(self) -> str:
        if not self.sequence:
            return ""
        return "".join(self.sequence.seq[a:b] for a,b in self.selected_ranges())

    def selected_ranges(self):
        if self._selection_parts:return list(self._selection_parts)
        if self._sel and self._sel[1]>self._sel[0]:
            return self._selection_focus.intersections(*self._sel) if self._selection_focus is not None else [self._sel]
        return []

    def selected_protein(self):
        if self._protein_selection is None:return ""
        key,a,b=self._protein_selection
        records,_,_=self._protein_records(key)
        return "".join(record[1] for record in records[a:b+1])

    def selected_coding_dna(self):
        if self._protein_selection is None:return self.selected_text()
        key,a,b=self._protein_selection;records,_,strand=self._protein_records(key)
        text="".join(self.sequence.seq[pos] for record in records[a:b+1] for pos in record[2])
        return text.translate(COMPLEMENT) if strand<0 else text

    def _clear_annotation_selection(self):
        self._cancel_primer_reveal()
        self._selection_focus=None
        self._selection_parts=[];self._protein_selection=None;self._protein_anchor=None
        self._protein_drag=False;self._active_feature=None;self._active_primer=None;self._active_primer_site=None

    def _emit_selection(self):
        self.selection_changed.emit(*(self.selection() or (self._caret,self._caret)))
        self.selection_parts_changed.emit(self.selected_ranges())
        self.caret_moved.emit(self._caret)
        self.viewport().update()

    def _select_parts(self,ranges):
        self._selection_parts=list(ranges)
        self._sel=self._selection_parts[0] if len(self._selection_parts)==1 else None
        if self._selection_parts:self._caret=self._selection_parts[0][0]
        self._anchor=self._caret;self._dragging=False
        self._emit_selection()

    def select_feature(self,feature,scroll=True):
        from ui.sequence_selection import feature_ranges
        feature=getattr(feature,"_original",feature)
        self._clear_annotation_selection();self._active_feature=feature
        self._select_parts(feature_ranges(feature,len(self.sequence)))
        if scroll and self.selected_ranges():self.scroll_to(self.selected_ranges()[0][0])
        self.feature_selected.emit(feature)

    def _select_primer(self, displayed, scroll=True):
        from ui.sequence_selection import compact_positions
        primer=self._resolve_primer(displayed)
        if primer is None or not displayed.is_bound:return None
        n=len(self.sequence)
        start,end=getattr(displayed,'_binding_range',(displayed.start,displayed.end))
        if not 0<=start<n or not start<end<=start+n or (not self.sequence.is_circular and end>n):return None
        self._clear_annotation_selection()
        ranges=[(start,min(n,end))]
        if self.sequence.is_circular and end>n:ranges.append((0,end-n))
        self._select_parts(compact_positions(pos for a,b in ranges for pos in range(a,b)))
        self._active_primer=primer
        self._active_primer_site=(start,end,displayed.strand)
        self.viewport().update()
        if scroll:
            self.request_primer_reveal()
        self.primer_selected.emit(primer)
        return primer

    def _resolve_primer(self, displayed):
        if self.sequence is None:return None
        original=getattr(displayed,'_original',None)
        if original is not None:
            return next((primer for primer in self.sequence.primers if primer is original),None)
        for primer in self.sequence.primers:
            if primer is displayed:return primer
        candidates=[primer for primer in self.sequence.primers
                    if primer.sequence==displayed.sequence]
        exact=next((primer for primer in candidates
                    if primer.name==displayed.name and (primer.start,primer.end)==(displayed.start,displayed.end)),None)
        if exact:return exact
        return next((primer for primer in candidates if primer.name==displayed.name),
                    candidates[0] if len(candidates)==1 else None)

    def select_range(self, start: int, end: int, scroll: bool = True):
        self._clear_annotation_selection()
        n = len(self.sequence.seq) if self.sequence else 0
        start, end = max(0, min(start, n)), max(0, min(end, n))
        self._sel = (start, end)
        self._anchor = start
        self._caret = end
        if scroll:
            self.scroll_to(start)
        self.viewport().update()
        self._emit_selection()

    def set_highlight(self, start: int | None, end: int | None = None):
        self._highlight = (start, end) if start is not None else None
        self.viewport().update()

    def set_find_hits(self, hits: list[tuple[int, int]]):
        self._find_hits = hits
        self.viewport().update()

    def caret(self) -> int:
        return self._caret

    def set_caret(self, pos: int, scroll: bool = True):
        n = len(self.sequence.seq) if self.sequence else 0
        self._caret = max(0, min(pos, n))
        self._sel = None
        self._clear_annotation_selection()
        self._anchor = None
        if scroll:
            self.scroll_to(self._caret)
        self._emit_selection()

    def scroll_overview_to(self,pos):
        """Browse a sequence block without changing its caret or annotation selection."""
        if self.n_lines:
            line=max(0,min(self.n_lines-1,int(pos)//self._bases_per_line))
            self.verticalScrollBar().setValue(self._line_offsets[line]);self.viewport().update()

    def scroll_to(self, pos: int):
        if not self.n_lines:return
        if self._focus_region is not None and not self._focus_region.contains(pos,caret=True):self.set_focus_region()
        line=min(self.n_lines-1,max(0,pos//self._bases_per_line))
        vs = self.verticalScrollBar()
        top=self._line_offsets[line]+self.line_geometry(line).top_offset
        if top<vs.value() or top+self._ch>vs.value()+self.viewport().height():
            vs.setValue(max(0,top-self.viewport().height()//3))

    def ensure_line_rect_visible(self,line,rect):
        """Reveal an annotation even when its DNA block exceeds the viewport."""
        self.ensure_content_rect_visible(rect.translated(0,self._line_offsets[line]))

    def ensure_content_rect_visible(self,rect):
        """Reveal a chosen content rectangle using both pixel scrollbars."""
        for bar,low,high,extent in ((self.verticalScrollBar(),rect.top(),rect.bottom(),self.viewport().height()),
                                     (self.horizontalScrollBar(),rect.left(),rect.right(),self.viewport().width())):
            if low<bar.value()+8:bar.setValue(max(0,math.floor(low)-8))
            elif high>bar.value()+extent-8:bar.setValue(max(0,math.ceil(high)-extent+8))

    def reveal_primer(self):
        """Reveal the active site and label, favouring its start for long/wrapped sites.

        A short site spanning two DNA lines is shown together when it fits. If a
        crowded block is taller than the viewport, its active label takes priority.
        Display options and the biological selection are never changed here.
        """
        if self.sequence is None or self._active_primer_site is None:return
        start,end,strand=self._active_primer_site;n=len(self.sequence)
        anchor_line=start//self._bases_per_line;all_rect=None;anchor_rect=None;anchor_label=None
        parts=[(start,min(end,n))]+([(0,end-n)] if end>n else [])
        for a,b in parts:
            for line in range(a//self._bases_per_line,(b-1)//self._bases_per_line+1):
                g=self.line_geometry(line);left=max(a,line*self._bases_per_line)-line*self._bases_per_line;right=min(b,(line+1)*self._bases_per_line)-line*self._bases_per_line
                dna=QRectF(self._x_for_index(left),g.top_offset,self._x_for_index(right-1)+self._cw-self._x_for_index(left),(2 if self._show_complement else 1)*self._ch)
                local=dna
                for primer,arrow,label,text in self._primer_geometry(line):
                    if self._primer_is_active(primer):
                        local=local.united(arrow).united(label)
                        if line==anchor_line:anchor_label=label.translated(0,self._line_offsets[line])
                content=local.translated(0,self._line_offsets[line]);all_rect=content if all_rect is None else all_rect.united(content)
                if line==anchor_line:anchor_rect=content
        if all_rect is None:return
        fits=lambda rect:rect.height()<=self.viewport().height()-16 and rect.width()<=self.viewport().width()-16
        target=all_rect if fits(all_rect) else anchor_rect
        if not fits(target) and anchor_label is not None:target=anchor_label
        self.ensure_content_rect_visible(target)

    def _cancel_primer_reveal(self):
        self._primer_focus_requested=False;self._primer_reveal_timer.stop()

    def request_primer_reveal(self):
        self._primer_focus_requested=True;self.reveal_primer();self._primer_reveal_timer.start(0)

    def flash_position(self, pos: int):
        from ui import motion
        if motion.reduced():return
        self._flash_animation.stop()
        self._flash = pos
        self._flash_alpha = 1.0
        self.viewport().update()
        self._flash_animation.start()
        self._flash_deadline.start(motion.duration('sequence_hint'))

    def _fade_flash(self, value):
        self._flash_alpha = float(value)
        self.viewport().update()

    def _clear_flash(self):
        self._flash_deadline.stop()
        self._flash = None
        self.viewport().update()

    def _expire_flash(self):
        self._flash_animation.stop();self._clear_flash()

    def _on_motion_changed(self):
        from ui import motion
        self._flash_animation.stop();self._flash_animation.setDuration(motion.duration('sequence_hint'))
        self._clear_flash()

    # ------------------------------------------------------------------ #
    def _compute_feature_rows(self):
        """Compute the maximum feature overlap depth (capped) for row layout."""
        if not self.sequence or not self._show_features:
            self._feature_rows = 1
            return
        events = []
        for f in self.sequence.display_features:
            if f.visible and f.end > f.start:
                events.append((f.start, 1))
                events.append((f.end, -1))
        events.sort(key=lambda e: (e[0], e[1]))
        depth = best = 0
        for _, d in events:
            depth += d
            best = max(best, depth)
        self._feature_rows = max(1,best)

    def _on_theme(self):
        self._cache.clear()
        self.viewport().update()

    def _toggle_blink(self):
        self._blink = not self._blink
        self.viewport().update()

    # ------------------------------------------------------------------ #
    # Coordinate mapping
    # ------------------------------------------------------------------ #
    def _x_for_index(self, idx_in_line: int) -> int:
        """x (canvas coords) of the left edge of base idx_in_line (0..60)."""
        gaps = idx_in_line // GROUP_SIZE if idx_in_line < self._bases_per_line else self._bases_per_line // GROUP_SIZE - 1
        return self._left + (idx_in_line + (gaps if self._group_bases else 0)) * self._cw

    def _pos_at(self, pt: QPoint, clamp_caret: bool = True) -> int:
        """Convert a viewport point to a base index (caret position)."""
        if self.sequence is None:
            return 0
        x = pt.x() + self.horizontalScrollBar().value()
        line = self.line_at_view_y(pt.y())
        line = max(0, min(line, self.n_lines - 1))
        col_px = x - self._left
        if col_px < 0:
            idx = 0
        else:
            col = (col_px + self._cw // 2) // self._cw if clamp_caret else col_px // self._cw
            if self._group_bases:
                group, within = divmod(int(col), GROUP_SIZE + 1)
                idx = min(self._bases_per_line, group * GROUP_SIZE + min(within, GROUP_SIZE))
            else:idx=min(self._bases_per_line,int(col))
        n = len(self.sequence.seq)
        position=max(0, min(line * self._bases_per_line + idx, n))
        return self._focus_region.clamp(position,line,self._bases_per_line) if self._focus_region is not None else position

    # ------------------------------------------------------------------ #
    # Painting
    # ------------------------------------------------------------------ #
    def paintEvent(self, event):
        p = QPainter(self.viewport())
        p.fillRect(self.viewport().rect(), QColor(theme.c("surface")))
        if not self.sequence or not self.sequence.seq:
            p.setPen(QColor(theme.c("text_dim")))
            p.setFont(theme.ui_font(12))
            p.drawText(self.viewport().rect(), Qt.AlignCenter,
                       "Open a file (Ctrl+O) or create a new sequence (Ctrl+N)")
            return
        if self._loading:
            p.setPen(QColor(theme.c("text_dim")))
            p.setFont(theme.ui_font(12))
            p.drawText(self.viewport().rect(), Qt.AlignCenter, "Loading…")
            return

        first,last = self.visible_line_range();lines=list(self.visible_line_indices())
        xoff = -self.horizontalScrollBar().value()
        vp_h = self.viewport().height()
        visible = last-first
        lw = max(self._line_width(), self.viewport().width())

        for i in lines:
            height=self.line_geometry(i).height;dpr=self.devicePixelRatioF()
            if height>4096 or lw*dpr>32767 or math.ceil(lw*dpr)*math.ceil(height*dpr)*4>MAX_LINE_IMAGE_BYTES:
                # Dense annotations retain every row; paint only the viewport instead
                # of allocating a potentially enormous offscreen line image.
                self._cache.pop(i,None)
                p.save()
                p.translate(xoff,self.line_view_y(i))
                p.setClipRect(QRectF(-xoff,-self.line_view_y(i),self.viewport().width(),vp_h),Qt.IntersectClip)
                self._paint_line(p,i)
                p.restore()
                continue
            pm = self._cache.get(i)
            dpr=self.devicePixelRatioF();height=self.line_geometry(i).height
            if pm is None or pm.width()!=int(lw*dpr) or pm.height()!=int(height*dpr) or pm.devicePixelRatioF()!=dpr:
                pm = self._render_line(i, lw)
                self._cache[i] = pm
            p.drawPixmap(xoff,self.line_view_y(i),pm)

        self._paint_overlays(p, first, xoff)
        self._paint_focus_mask(p,lines,xoff)

        # Keep cache bounded
        if len(self._cache) > 400:
            keep = set(range(first - 100, first + visible + 100))
            for k in [k for k in self._cache if k not in keep]:
                del self._cache[k]
        size=sum(pm.width()*pm.height()*4 for pm in self._cache.values())
        if size>MAX_SEQUENCE_CACHE_BYTES:
            # Retain the visible lines and nearest neighbors, with a byte budget
            # rather than allowing hundreds of wide/high-DPI images to pile up.
            for key in sorted(self._cache,key=lambda key:0 if first<=key<last else min(abs(key-first),abs(key-last))+1,reverse=True):
                if size<=MAX_SEQUENCE_CACHE_BYTES:break
                image=self._cache.pop(key);size-=image.width()*image.height()*4

    def _base_color(self,base,position,strand,default):
        if not self._show_base_colors:return default
        from core.display_annotations import nucleotide_color
        if self._color_mode in ("History Colors","Custom DNA Colors"):
            regions=self.sequence.history_colors if self._color_mode=="History Colors" else self.sequence.dna_colors
            for region in reversed(regions):
                if region.get("strand",0) in (0,strand) and region["start"]<=position<region["end"]:
                    return QColor(region["color"])
            return default
        return QColor(nucleotide_color(base,self._color_mode) or default.name())

    def _render_line(self, line: int, width: int) -> QPixmap:
        geometry=self.line_geometry(line)
        dpr = self.devicePixelRatioF()
        pm = QPixmap(int(width * dpr), int(geometry.height * dpr))
        pm.setDevicePixelRatio(dpr)
        pm.fill(QColor(theme.c("surface")))
        p = QPainter(pm)
        self._paint_line(p,line)
        p.end()
        return pm

    def _paint_line(self,p,line):
        geometry=self.line_geometry(line)
        p.setRenderHint(QPainter.TextAntialiasing)

        seq = self.sequence.seq
        n = len(seq)
        start = line * self._bases_per_line
        end = min(n, start + self._bases_per_line)
        chunk = seq[start:end]

        y_top = geometry.top_offset + self._ascent
        y_bot = y_top + self._ch

        # Gutter number
        p.setFont(self._small_font)
        p.setPen(QColor(theme.c("text_dim")))
        if self._group_bases:
            p.drawText(QRect(0, geometry.top_offset, self._gutter, self._ch),Qt.AlignRight | Qt.AlignVCenter,f'{start+1:,}')
        else:
            p.drawText(QRect(0,geometry.top_offset,self._gutter,self._ch),Qt.AlignRight|Qt.AlignVCenter,'5′')
            if self._show_complement:p.drawText(QRect(0,geometry.top_offset+self._ch,self._gutter,self._ch),Qt.AlignRight|Qt.AlignVCenter,'3′')
            right=self._x_for_index(end-start-1)+self._cw+8
            p.drawText(QRect(right,geometry.top_offset,48,self._ch*(2 if self._show_complement else 1)),Qt.AlignLeft|Qt.AlignVCenter,f'{end:,}')

        # Bases (top strand + complement)
        p.setFont(self._font)
        text_col = QColor(theme.c("text"))
        dim_col = QColor(theme.c("text_dim"))
        clip=p.clipBoundingRect() if p.hasClipping() else None
        for i, base in enumerate(chunk):
            x = self._x_for_index(i)
            if clip is not None and (x+self._cw<clip.left() or x>clip.right()):continue
            p.setPen(self._base_color(base,start+i,1,text_col))
            p.drawText(x, y_top, base)
            if self._show_complement:
                p.setPen(self._base_color(base.translate(COMPLEMENT),start+i,-1,dim_col))
                p.drawText(x, y_bot, base.translate(COMPLEMENT))

        # Ruler ticks every 10 bases
        p.setPen(QPen(QColor(theme.c("border")), 1))
        tick_y = geometry.top_offset - 2
        for g in range(0, self._bases_per_line + 1, GROUP_SIZE):
            if start + g > n:
                break
            x = self._x_for_index(min(g, self._bases_per_line - 1)) + (self._cw if g == self._bases_per_line else 0)
            p.drawLine(x, tick_y, x, tick_y + 2)

        # Enzyme cut marks
        if self._show_enzymes and self._enzyme_sites:
            self._paint_enzymes(p, start, end)

        # Primers
        if self._show_primers and self._display_primers:
            self._paint_primers(p, start, end)

        # Feature bars
        if self._show_features and self.sequence.display_features:
            self._paint_features(p, start, end)

        self._paint_translation_tracks(p,start,end)

    def _protein_records(self,key):
        cached=self._protein_records_cache.get(key)
        if cached is not None:return cached
        if key[0]!="frame" or self.sequence is None:return [],{},1
        from smart_tools.sequence_tracks import six_frame_cells
        frame=key[1]
        cells=list(six_frame_cells(self.sequence.seq,0,len(self.sequence),frame,self._genetic_code))
        cells.sort(reverse=frame<0)
        records=[(centre,amino,(centre-1,centre,centre+1) if frame>0 else (centre+1,centre,centre-1)) for centre,amino in cells]
        cached=(records,{record[0]:i for i,record in enumerate(records)},1 if frame>0 else -1)
        self._protein_records_cache[key]=cached
        return cached

    def _translation_geometry(self,start,end,vertical_bounds=None):
        if self.sequence is None:return
        geometry=self.line_geometry(start//self._bases_per_line)
        def cell(key,index,centre,amino,positions,strand,baseline):
            x=self._x_for_index(centre-start)+self._cw/2
            return (key,index,amino,positions,strand,QRectF(x-1.5*self._cw,baseline-self._protein_ascent,3*self._cw,self._protein_height))
        entries=geometry.coding_entries
        if vertical_bounds is not None:
            from bisect import bisect_left,bisect_right
            from math import ceil,floor
            low,high=vertical_bounds
            first=ceil((low-geometry.extra_y-1-self._protein_height)/self._protein_step)
            last=floor((high-geometry.extra_y-1)/self._protein_step)
            entries=entries[bisect_left(geometry.coding_entry_rows,first):bisect_right(geometry.coding_entry_rows,last)]
        for track,index,lane in entries:
            feature,cells=self._coding_tracks[track]
            if not self._show_translations:break
            key=("cds",id(feature));records,lookup,strand=self._protein_records(key)
            centre,amino,positions=records[index]
            yield cell(key,index,centre,amino,positions,strand,geometry.extra_y+lane*self._protein_step+self._protein_baseline)
        from smart_tools.sequence_tracks import six_frame_cells
        for row,frame in enumerate(sorted(self._visible_frames,key=lambda f:(f<0,abs(f)))):
            baseline=geometry.extra_y+(geometry.coding_rows+row)*self._protein_step+self._protein_baseline
            if vertical_bounds is not None and (baseline+self._protein_height-self._protein_ascent<low or baseline-self._protein_ascent>high):continue
            key=("frame",frame);offset=abs(frame)-1
            for centre,amino in six_frame_cells(self.sequence.seq,start,end,frame,self._genetic_code):
                positions=(centre-1,centre,centre+1) if frame>0 else (centre+1,centre,centre-1)
                index=(centre-offset-1)//3 if frame>0 else (len(self.sequence)-offset-2-centre)//3
                yield cell(key,index,centre,amino,positions,1 if frame>0 else -1,
                           baseline)

    def _paint_translation_tracks(self,p,start,end):
        from smart_tools.sequence_tracks import THREE_LETTER
        p.setFont(self._protein_font);labels=set()
        feature_colors={id(feature):feature.color for feature,_ in self._coding_tracks}
        clip=p.clipBoundingRect() if p.hasClipping() else None
        bounds=(clip.top(),clip.bottom()) if clip is not None else None
        for key,index,amino,positions,strand,rect in self._translation_geometry(start,end,bounds):
            if clip is not None and not rect.intersects(clip):continue
            baseline=rect.top()+self._protein_ascent
            label=("ORF" if self._orf_only else "Protein") if key[0]=="cds" else f"{key[1]:+}"
            if key[0]=="cds" and not self._orf_only:
                feature=next((f for f,_ in self._coding_tracks if id(f)==key[1]),None)
                try:number=index+int(feature.qualifiers.get("gge_translation_number_start",1)) if feature else index+1
                except (TypeError,ValueError):number=index+1
                label=f"aa {number}"
            if baseline not in labels:
                p.setPen(QColor(theme.c("text_dim")));p.drawText(QPointF(3,baseline),label);labels.add(baseline)
            text=THREE_LETTER.get(amino,"Xaa") if self._three_letter else amino
            width=QFontMetrics(p.font()).horizontalAdvance(text)
            color=feature_colors.get(key[1]) if key[0]=="cds" else theme.c("text")
            if key[0]=='cds' and color:
                band=QColor(color);band.setAlpha(35 if theme.is_dark() else 25);p.fillRect(rect,band)
                ink=QColor(color)
                if not theme.is_dark() and ink.lightnessF()>.45:ink=ink.darker(185)
                elif theme.is_dark() and ink.lightnessF()<.35:ink=ink.lighter(180)
                color=ink.name()
            p.setPen(QColor(theme.c("danger") if amino=="*" else color or theme.c("text")))
            p.drawText(QPointF(rect.center().x()-width/2,baseline),text)
        if self._show_orfs:
            geometry=self.line_geometry(start//self._bases_per_line)
            n=len(self.sequence);y=geometry.orf_y
            p.setFont(theme.ui_font(8))
            for orf,left,right in geometry.orf_entries:
                row=orf.frame-1+(0 if orf.strand==1 else 3)
                if row not in geometry.orf_rows:continue
                yy=y+geometry.orf_rows[row]*15
                a,b=max(start,left),min(end,right)
                if b<=a:continue
                x1=self._x_for_index(a-start);x2=self._x_for_index(b-start-1)+self._cw
                color=QColor(theme.c("primer_fwd") if orf.strand==1 else theme.c("primer_rev"))
                fill=QColor(color);fill.setAlpha(70);p.fillRect(QRectF(x1,yy,x2-x1,13),fill)
                p.setPen(QPen(color,1));p.drawLine(x1,yy+12,x2,yy+12)
                label=f"ORF {orf.strand*orf.frame:+}"
                if x2-x1>QFontMetrics(p.font()).horizontalAdvance(label)+5:p.drawText(QPointF(x1+2,yy+10),label)

    def _layout_primer_rows(self):
        self._primer_rows = {}
        self._primer_duplexes = {}
        self._primer_level_cache={}
        self._primer_label_spans={}
        self._fwd_rows = self._rev_rows = 0
        if self.sequence is None: return
        from core.hybridization import display_primers
        try:self._display_primers=display_primers(self.sequence,split=True)
        except ValueError as exc:
            self._display_primers=[];self.translation_warnings.append(str(exc))
        row_ends = {}
        fm = QFontMetrics(self._label_font)
        for primer in sorted(self._display_primers, key=lambda p:p.start):
            if not primer.visible or not primer.is_bound: continue
            from core.primer_duplex import primer_duplex
            try:self._primer_duplexes[id(primer)] = primer_duplex(self.sequence, primer)
            except ValueError:self._primer_duplexes[id(primer)] = ()
            for line in range(primer.start // self._bases_per_line, (primer.end-1) // self._bases_per_line+1):
                start = line * self._bases_per_line
                a, b = max(primer.start,start)-start, min(primer.end,start+self._bases_per_line)-start
                label_left,width,text=self._primer_label_span(a,primer.name,fm)
                self._primer_label_spans[(line,primer.strand,id(primer),a,b)]=(label_left,width,text)
                left = min(self._x_for_index(a),label_left)
                right = max(self._x_for_index(max(a,b-1))+self._cw,label_left+width)
                # Extensions have their own raised track. Reserve its bounded
                # width so adjacent primer labels never paint through it.
                if any(base.state=='unpaired' for base in self._primer_duplexes[id(primer)]):
                    left=self._left;right=self._x_for_index(self._bases_per_line)+self._cw
                key = (line,primer.strand)
                ends = row_ends.setdefault(key,[])
                row = next((i for i,end in enumerate(ends) if end+6<=left),len(ends))
                if row == len(ends):ends.append(0)
                ends[row] = right
                self._primer_rows.setdefault(key,[]).append((primer,a,b,row))
                if primer.strand == 1:self._fwd_rows=max(self._fwd_rows,row+1)
                else:self._rev_rows=max(self._rev_rows,row+1)

    def _layout_enzyme_labels(self):
        self._layout_primer_rows()
        """Assign distinct rows to overlapping labels, grouping identical cut positions."""
        self._enzyme_label_layout = {}
        self._enzyme_label_lefts={};self._enzyme_label_details={}
        self._enzyme_label_overflow={};self._enzyme_marks_by_line={}
        if self.sequence is None or not len(self.sequence):return
        n=len(self.sequence)
        groups = {}
        for site in self._enzyme_sites:
            if not 0<=site.cut_top<=n:continue
            groups.setdefault(site.cut_top, set()).add(site.enzyme)
            for cut,strand in ((site.cut_top,1),(site.cut_bottom,-1)):
                if 0<=cut<=n:
                    line=min(cut,n-1)//self._bases_per_line
                    self._enzyme_marks_by_line.setdefault(line,[]).append((cut,strand,site))
        fm = QFontMetrics(self._label_font)
        row_ends = {}
        from ui.label_layout import elide_label
        for cut, names in sorted(groups.items()):
            line=min(cut,n-1)//self._bases_per_line;idx=cut-line*self._bases_per_line
            suffix=f' ({cut+1:,})' if cut<n else f' (after {n:,})'
            full_text=", ".join(sorted(names))+suffix
            right=self._x_for_index(self._bases_per_line)+self._cw
            text=elide_label(full_text,fm,min(260,right-self._left),suffix)
            x = self._x_for_index(idx)
            left = max(self._left,min(x-fm.horizontalAdvance(text)/2,right-fm.horizontalAdvance(text)))
            self._enzyme_label_details[cut]=full_text
            ends = row_ends.setdefault(line, [])
            row = next((i for i, end in enumerate(ends) if end + 6 <= left), len(ends))
            if row>=6:
                self._enzyme_label_overflow.setdefault(line,[]).append(cut);continue
            if row == len(ends): ends.append(0)
            ends[row] = left + fm.horizontalAdvance(text)
            self._enzyme_label_lefts[cut]=left
            self._enzyme_label_layout.setdefault(line, []).append((cut, text, row))

    def _enzyme_geometry(self,line):
        if not self._show_enzymes:return
        geometry=self.line_geometry(line)
        fm=QFontMetrics(self._label_font)
        for cut,text,row in self._enzyme_label_layout.get(line,[]):
            baseline=geometry.top_offset-8-row*self._enzyme_row_step-geometry.fwd_height
            rect=QRectF(self._enzyme_label_lefts[cut],baseline-fm.ascent(),fm.horizontalAdvance(text),fm.height())
            yield 'enzyme',cut,self._enzyme_label_details[cut],rect,text
        omitted=self._enzyme_label_overflow.get(line,[])
        if omitted:
            text=f'+{len(omitted)} cuts'
            yield 'enzyme_overflow',line,'Additional enzyme labels. Click to review every cut on this DNA line.',QRectF(2,3,self._left-10,fm.height()+4),text

    def _paint_enzymes(self, p: QPainter, start: int, end: int):
        p.setFont(self._label_font)
        fm = QFontMetrics(self._label_font)
        col = QColor(theme.c("enzyme"))
        line=start//self._bases_per_line
        y_base = self.line_geometry(line).top_offset
        for cut,strand,site in self._enzyme_marks_by_line.get(line,[]):
            if strand<0 and not self._show_complement:continue
            x = self._x_for_index(cut-start)
            p.setPen(QPen(col, 1.2))
            if strand>0:p.drawLine(x,y_base-1,x,y_base+self._ch-2)
            else:p.drawLine(x,y_base+self._ch,x,y_base+2*self._ch-2)
            other=site.cut_bottom
            if strand>0 and self._show_complement and 0<=other<=len(self.sequence) and min(other,len(self.sequence)-1)//self._bases_per_line==line:
                bx=self._x_for_index(other-start)
                p.drawLine(min(x,bx),y_base+self._ch-2,max(x,bx),y_base+self._ch-2)
        geometry=list(self._enzyme_geometry(line))
        for kind,cut,_,rect,text in geometry:
            p.setPen(QPen(col,0.7))
            if kind=='enzyme':
                x=self._x_for_index(cut-start)
                p.drawLine(QPointF(x,rect.bottom()+1),QPointF(x,y_base-1))
        for kind,cut,_,rect,text in geometry:
            # Mask leader lines beneath labels instead of drawing through names.
            p.fillRect(rect.adjusted(-2,-1,2,1),QColor(theme.c('surface')))
            p.setPen(col)
            p.drawText(rect,Qt.AlignLeft|Qt.AlignVCenter,text)

    def _primer_label_span(self,a,name,metrics):
        from ui.label_layout import elide_label
        right=self._x_for_index(self._bases_per_line-1)+self._cw
        width=min(metrics.horizontalAdvance(name),280,max(0,right-self._left))
        left=max(self._left,min(self._x_for_index(a),right-width))
        return left,width,elide_label(name,metrics,width)

    def _primer_geometry(self,line):
        if not self._show_primers:return
        geometry=self.line_geometry(line)
        fm=QFontMetrics(self._label_font)
        for strand in (1,-1):
            for primer,a,b,row in self._primer_rows.get((line,strand),[]):
                x1=self._x_for_index(a);x2=self._x_for_index(b-1)+self._cw
                offset=(geometry.fwd_offsets if strand==1 else geometry.rev_offsets)[row]
                y=geometry.top_offset-3-offset if strand==1 else geometry.primer_bottom_y+4+offset
                left,width,text=self._primer_label_spans[(line,strand,id(primer),a,b)]
                levels=self.primer_levels(primer)
                label_top=y-6-levels*self._ch-fm.height() if strand==1 else y+4+levels*self._ch
                label=QRectF(left,label_top,width,fm.height())
                arrow=QRectF(x1,y-3,x2-x1,6)
                yield primer,arrow,label,text

    def _primer_is_active(self,primer):
        if self._active_primer is None or self._resolve_primer(primer) is not self._active_primer:return False
        start,end=getattr(primer,'_binding_range',(primer.start,primer.end))
        return self._active_primer_site==(start,end,primer.strand)

    def _paint_primers(self, p: QPainter, start: int, end: int):
        p.setFont(self._label_font)
        for primer,arrow,label,text in self._primer_geometry(start//self._bases_per_line):
            x1,x2,y=arrow.left(),arrow.right(),arrow.center().y()
            from ui.primer_colors import primer_color
            color=QColor(primer_color(primer))
            p.fillRect(label.adjusted(-1,-1,1,1),QColor(theme.c('surface')))
            p.setPen(QPen(color,2));p.drawLine(QPointF(x1,y),QPointF(x2,y))
            tip=x2 if primer.strand==1 else x1;direction=-1 if primer.strand==1 else 1
            path=QPainterPath();path.moveTo(tip,y);path.lineTo(tip+direction*5,y-3);path.lineTo(tip+direction*5,y+3);path.closeSubpath()
            p.fillPath(path,color);p.setPen(color)
            p.drawText(label,Qt.AlignLeft|Qt.AlignVCenter,text)
            p.setFont(self._font)
            for rect,letters,state in self._primer_base_geometry(primer,arrow,start//self._bases_per_line):
                p.fillRect(rect,QColor(theme.c('surface')))
                p.setPen(QColor(theme.c('danger') if state in ('unpaired','mismatch') else theme.c('warning') if state=='ambiguous' else primer_color(primer)))
                p.drawText(rect,Qt.AlignCenter,letters)
            p.setFont(self._label_font)

    def _primer_base_geometry(self,primer,arrow,line):
        """Only literal footprint bases occupy genomic columns; tails are badges."""
        bases=getattr(self,'_primer_duplexes',{}).get(id(primer),())
        y=arrow.center().y();start=line*self._bases_per_line
        for base in bases:
            if base.position is None or not start<=base.position<start+self._bases_per_line or not primer.start<=base.position<primer.end:continue
            levels=self.primer_levels(primer)
            top=(y-4-self._ch if base.state=='match' else y-4-2*self._ch) if primer.strand==1 else (y+4+(levels-1)*self._ch if base.state=='match' else y+4+(levels-2)*self._ch)
            yield QRectF(self._x_for_index(base.position-start),top,self._cw,self._ch),base.base,base.state
        paired=[i for i,b in enumerate(bases) if b.position is not None]
        if not paired:return
        for tail,anchor in ((bases[:paired[0]],bases[paired[0]]),(bases[paired[-1]+1:],bases[paired[-1]])):
            if not tail or anchor.position//self._bases_per_line!=line or not primer.start<=anchor.position<primer.end:continue
            text=''.join(b.base for b in tail)
            from ui.label_layout import elide_label
            fm=QFontMetrics(self._font)
            suffix=f' ({len(tail)} nt)'
            text=elide_label(text+suffix,fm,min(260,self._bases_per_line*self._cw),suffix) if len(text)*self._cw>260 else text
            width=fm.horizontalAdvance(text)+6
            right=self._x_for_index(self._bases_per_line-1)+self._cw
            left=max(self._left,min(self._x_for_index(anchor.position-start),right-width))
            top=y-4-3*self._ch if primer.strand==1 else y+4
            yield QRectF(left,top,width,self._ch),text,'unpaired'

    def primer_levels(self,primer):
        cache=getattr(self,'_primer_level_cache',None)
        if cache is None:self._primer_level_cache={};cache=self._primer_level_cache
        if id(primer) in cache:return cache[id(primer)]
        bases=getattr(self,'_primer_duplexes',{}).get(id(primer),())
        levels=3 if any(base.position is None for base in bases) else 2 if any(base.state!='match' for base in bases) else 1
        cache[id(primer)]=levels;return levels

    def _feature_geometry(self,start,end):
        if not self.sequence or not self._show_features:return
        geometry=self.line_geometry(start//self._bases_per_line)
        for f,a,b,row in geometry.feature_entries:
            x1 = self._x_for_index(a)
            x2 = self._x_for_index(b - 1) + self._cw
            y = geometry.feature_y + row * 13
            yield f,QRectF(x1,y,x2-x1,10)

    def _paint_features(self, p: QPainter, start: int, end: int):
        p.setFont(self._label_font)
        fm=QFontMetrics(self._label_font)
        for f,rect in self._feature_geometry(start,end):
            x1,x2,y=int(rect.left()),int(rect.right()),int(rect.top())
            col = QColor(f.color or theme.c("text_dim"))
            path = QPainterPath()
            h = 10
            arrow = 5 if (x2 - x1) > 12 else 0
            if f.strand == 1:
                tip = arrow if f.end <= end else 0
                path.moveTo(x1, y)
                path.lineTo(x2 - tip, y)
                path.lineTo(x2, y + h / 2)
                path.lineTo(x2 - tip, y + h)
                path.lineTo(x1, y + h)
            else:
                tip = arrow if f.start >= start else 0
                path.moveTo(x2, y)
                path.lineTo(x1 + tip, y)
                path.lineTo(x1, y + h / 2)
                path.lineTo(x1 + tip, y + h)
                path.lineTo(x2, y + h)
            path.closeSubpath()
            p.fillPath(path, col)
            label = f.label
            tw = fm.horizontalAdvance(label)
            if tw + 6 < (x2 - x1):
                lum = 0.299 * col.red() + 0.587 * col.green() + 0.114 * col.blue()
                p.setPen(QColor("#000000") if lum > 150 else QColor("#ffffff"))
                p.drawText(QRect(x1, y, x2 - x1, h), Qt.AlignCenter, label)

    def _paint_overlays(self, p: QPainter, first: int, xoff: int):
        """Selection, highlight, find hits and caret (drawn on top, not cached)."""
        n = len(self.sequence.seq)
        vp_h = self.viewport().height()
        _,last=self.visible_line_range();visible=last-first;lines=list(self.visible_line_indices());line_set=set(lines)
        vis_start = first * self._bases_per_line
        vis_end = min(n, (first + visible) * self._bases_per_line)

        def _fill_range(a: int, b: int, color: QColor, both: bool = True):
            a, b = max(a, vis_start), min(b, vis_end)
            if b <= a:
                return
            strands = 2 if (self._show_complement and both) else 1
            for line in lines:
                ls = line * self._bases_per_line
                if not a<ls+self._bases_per_line or not b>ls:continue
                s = max(a, ls) - ls
                e = min(b, ls + self._bases_per_line) - ls
                x1 = self._x_for_index(s) + xoff
                x2 = self._x_for_index(e - 1) + self._cw + xoff
                y = self.line_view_y(line) + self.line_geometry(line).top_offset
                p.fillRect(QRect(x1, y, x2 - x1, strands * self._ch), color)

        p.setCompositionMode(QPainter.CompositionMode_Multiply if not theme.is_dark()
                             else QPainter.CompositionMode_Screen)
        for a, b in self._find_hits:
            _fill_range(a, b, QColor(theme.c("warning")).darker(120) if theme.is_dark()
                        else QColor("#ffe58a"))
        if self._highlight and self._highlight[1] is not None:
            _fill_range(self._highlight[0], self._highlight[1], QColor(theme.c("accent")).darker(200)
                        if theme.is_dark() else QColor("#d6e6ff"))
        for a,b in self.selected_ranges():
            _fill_range(a,b,QColor(theme.c("selection")))
        p.setCompositionMode(QPainter.CompositionMode_SourceOver)
        for line in lines:
            start=line*self._bases_per_line;end=min(n,start+self._bases_per_line)
            yoff=self.line_view_y(line)
            if self._active_primer:
                for primer,arrow,label,text in self._primer_geometry(line):
                    if not self._primer_is_active(primer):continue
                    rect=label if label.width() else arrow
                    p.setPen(QPen(QColor(theme.c("accent")),1.5));p.setBrush(Qt.NoBrush)
                    p.drawRoundedRect(rect.translated(xoff,yoff).adjusted(-2,-1,2,1),2,2)
            if self._protein_selection:
                key,a,b=self._protein_selection
                for track,index,amino,positions,strand,rect in self._translation_geometry(start,end,(-yoff,self.viewport().height()-yoff)):
                    if track==key and a<=index<=b:
                        color=QColor(theme.c("accent"));color.setAlpha(75)
                        p.fillRect(rect.translated(xoff,yoff),color)
                        p.setPen(QPen(QColor(theme.c("accent")),1))
                        p.drawRect(rect.translated(xoff,yoff))
            if self._active_feature:
                for feature,rect in self._feature_geometry(start,end):
                    if getattr(feature,"_original",feature) is self._active_feature:
                        p.setPen(QPen(QColor(theme.c("accent")),2));p.setBrush(Qt.NoBrush)
                        p.drawRect(rect.translated(xoff,yoff))

        # Flash dot at an edit position
        flash = getattr(self, "_flash", None)
        if flash is not None and vis_start <= flash <= vis_end and flash//self._bases_per_line in line_set:
            line, idx = divmod(flash, self._bases_per_line)
            x = self._x_for_index(idx) + xoff
            y = self.line_view_y(line) + self.line_geometry(line).top_offset - 4
            color = QColor(theme.c("accent"))
            color.setAlphaF(self._flash_alpha)
            p.setBrush(QBrush(color))
            p.setPen(Qt.NoPen)
            p.drawEllipse(QPoint(x, y), 4, 4)

        # Caret
        if (not self._edit_mode or self._blink) and self.hasFocus():
            line, idx = divmod(self._caret, self._bases_per_line)
            if self._caret == n and idx == 0 and n > 0 and n % self._bases_per_line == 0:
                line, idx = line - 1, self._bases_per_line
            if line in line_set:
                x = (self._x_for_index(idx) if idx < self._bases_per_line
                     else self._x_for_index(self._bases_per_line - 1) + self._cw) + xoff
                y = self.line_view_y(line) + self.line_geometry(line).top_offset
                p.setPen(QPen(QColor(theme.c("accent")),2 if self._edit_mode else 1))
                p.drawLine(x,y-2,x,y+(2 if self._show_complement else 1)*self._ch+2)

    def _paint_focus_mask(self,p,lines,xoff):
        region=self._focus_region
        if region is None:return
        p.setCompositionMode(QPainter.CompositionMode_SourceOver)
        for line in lines:
            start=line*self._bases_per_line;end=min(len(self.sequence),start+self._bases_per_line)
            parts=region.intersections(start,end);cursor=start;y=self.line_view_y(line);height=self.line_geometry(line).height
            for a,b in parts+[(end,end)]:
                if cursor<a:
                    x1=self._x_for_index(cursor-start)+xoff;x2=self._x_for_index(a-start-1)+self._cw+xoff
                    p.fillRect(QRectF(x1,y,x2-x1,height),QColor(theme.c('surface')))
                cursor=b
            p.setPen(QPen(QColor(theme.c('accent')),1,Qt.DashLine))
            for a,b in parts:
                for boundary in (a,b):
                    if start<boundary<end:
                        x=self._x_for_index(boundary-start)+xoff;p.drawLine(QPointF(x,y+3),QPointF(x,y+height-3))

    # ------------------------------------------------------------------ #
    # Mouse
    # ------------------------------------------------------------------ #
    def _annotation_at(self,point):
        if self.sequence is None or point.y()<0:return None
        if self.verticalScrollBar().value()+point.y()>=self._line_offsets[-1]:return None
        line=self.line_at_view_y(point.y())
        if not 0<=line<self.n_lines:return None
        local=QPointF(point.x()+self.horizontalScrollBar().value(),point.y()-self.line_view_y(line))
        if self._focus_region is not None:
            ranges=self._focus_region.intersections(line*self._bases_per_line,min(len(self.sequence),(line+1)*self._bases_per_line))
            if not any(self._x_for_index(a-line*self._bases_per_line)<=local.x()<=self._x_for_index(b-line*self._bases_per_line-1)+self._cw for a,b in ranges):return None
        start=line*self._bases_per_line;end=min(len(self.sequence),start+self._bases_per_line)
        if self._show_enzymes:
            for kind,cut,text,rect,_ in self._enzyme_geometry(line):
                if rect.contains(local):return kind,cut,text
            for cut,strand,site in self._enzyme_marks_by_line.get(line,[]):
                if strand<0 and not self._show_complement:continue
                x=self._x_for_index(cut-start)
                y=self.line_geometry(line).top_offset+(self._ch if strand<0 else 0)
                if QRectF(x-2,y-1,4,self._ch).contains(local):
                    if strand>0:return 'enzyme',cut,self._enzyme_label_details.get(cut,site.enzyme)+' · top-strand cut'
                    coordinate=f'before base {cut+1:,}' if cut<len(self.sequence) else f'after base {len(self.sequence):,}'
                    return 'enzyme',cut,site.enzyme+' · bottom-strand cut '+coordinate
        primer=self._primer_at(local,line)
        if primer is not None:return ("primer",primer)
        for feature,rect in reversed(list(self._feature_geometry(start,end))):
            if rect.adjusted(0,-1,0,1).contains(local):return ("feature",feature)
        hits=[cell for cell in self._translation_geometry(start,end,(local.y(),local.y())) if cell[-1].contains(local)]
        if hits:return ("protein",min(hits,key=lambda cell:abs(local.x()-cell[-1].center().x())))
        return None

    def _show_enzyme_overflow(self,line):
        if self.sequence is None or not len(self.sequence):return
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        from core.enzyme_review_export import source_identity
        source=self.sequence;snapshot=(source.seq,source.is_circular);n=len(source)
        rows=[(cut,text) for cut,text in sorted(self._enzyme_label_details.items()) if line is None or min(cut,n-1)//self._bases_per_line==line]
        current=lambda:self.sequence is source and (source.seq,source.is_circular)==snapshot
        try:dialog=SequenceEnzymeReview(rows,n,0 if line is None else line*self._bases_per_line,n if line is None else min(n,(line+1)*self._bases_per_line),self,current,whole_document=line is None,source_info=source_identity(source))
        except ValueError as error:
            QMessageBox.information(self,'Enzyme Review',str(error));return
        dialog.cut_requested.connect(self.set_caret)
        dialog.cut_requested.connect(self.enzyme_review_cut.emit)
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _primer_at(self,point,line):
        for primer,arrow,label,text in reversed(list(self._primer_geometry(line))):
            if arrow.adjusted(-2,-1,2,1).contains(point) or label.adjusted(-1,-1,1,1).contains(point):return primer
            if any(rect.contains(point) for rect,_,_ in self._primer_base_geometry(primer,arrow,line)):return primer
        return None

    def _choose_protein(self,key,index,extend=False):
        from ui.sequence_selection import compact_positions
        records,_,_=self._protein_records(key)
        if not records:return
        index=max(0,min(index,len(records)-1))
        if not extend or self._protein_anchor is None or self._protein_anchor[0]!=key:
            self._protein_anchor=(key,index)
        a,b=sorted((self._protein_anchor[1],index))
        self._protein_selection=(key,a,b)
        self._protein_focus=index;self._active_feature=None;self._active_primer=None
        self._select_parts(compact_positions(pos for record in records[a:b+1] for pos in record[2]))

    def annotation_edit_blocked(self):
        if self._active_feature is not None or self._active_primer is not None:
            self.selection_notice.emit("Annotation selected. Click or drag DNA bases to edit the sequence.")
            return True
        if self._protein_selection is not None or len(self.selected_ranges())>1:
            self.selection_notice.emit("Select a contiguous DNA region to edit bases")
            return True
        return False

    def delete_annotation_selection(self):
        if self.core is None:return False
        annotation=self._active_feature if self._active_feature is not None else self._active_primer
        if annotation is None:return False
        ranges=self.selected_ranges()
        if self._active_feature is not None:
            if not any(item is annotation for item in self.sequence.features):
                self.selection_notice.emit("Click the feature again to select its current annotation.");return True
            self.core.remove_feature(annotation)
        else:
            if not any(item is annotation for item in self.sequence.primers):
                self.selection_notice.emit("Click the primer again to select its current annotation.");return True
            self.core.remove_primer(annotation)
        self._clear_annotation_selection();self._select_parts(ranges)
        return True

    def select_translation(self):
        if self._protein_selection is None:return
        key=self._protein_selection[0]
        records,_,_=self._protein_records(key)
        if not records:return
        self._choose_protein(key,0)
        self._choose_protein(key,len(records)-1,True)

    def mousePressEvent(self, e: QMouseEvent):
        if not self.sequence or e.button() != Qt.LeftButton:
            return
        point=e.position().toPoint();hit=self._annotation_at(point)
        self._edge_scroll.stop()
        self.setFocus()
        if hit:
            if hit[0]=="feature":self.select_feature(hit[1],scroll=False)
            elif hit[0]=="primer":self._select_primer(hit[1],scroll=False)
            elif hit[0]=='enzyme':self.set_caret(hit[1])
            elif hit[0]=='enzyme_overflow':self._show_enzyme_overflow(hit[1])
            else:
                key,index,*_=hit[1]
                self._choose_protein(key,index,bool(e.modifiers()&Qt.ShiftModifier))
                self._protein_drag=True
            return
        self._clear_annotation_selection()
        pos = self._pos_at(point)
        self._selection_focus=self._focus_region
        if e.modifiers() & Qt.ShiftModifier and self._anchor is not None:
            self._sel = (min(self._anchor, pos), max(self._anchor, pos))
        else:
            self._anchor = pos
            self._sel = None
        self._caret = pos
        self._dragging = True
        self._edge_scroll.track(point)
        self.setFocus()
        self.caret_moved.emit(pos)
        self._emit_selection()
        self.viewport().update()

    def mouseMoveEvent(self, e: QMouseEvent):
        if self._protein_drag and self._protein_anchor:
            hit=self._annotation_at(e.position().toPoint())
            if hit and hit[0]=="protein" and hit[1][0]==self._protein_anchor[0]:
                self._choose_protein(hit[1][0],hit[1][1],True)
            return
        if self._dragging and self._anchor is not None and self.sequence:
            pos = self._pos_at(e.position().toPoint())
            self._sel = (min(self._anchor, pos), max(self._anchor, pos))
            self._caret = pos
            self._edge_scroll.track(e.position().toPoint())
            self._emit_selection()
            self.viewport().update()
        else:
            hit=self._annotation_at(e.position().toPoint())
            self.viewport().setCursor(Qt.PointingHandCursor if hit else Qt.IBeamCursor)
            if hit and hit[0]=="feature":self.viewport().setToolTip(str(hit[1].label)+" — click to select its DNA")
            elif hit and hit[0] in ('enzyme','enzyme_overflow'):
                from html import escape
                self.viewport().setToolTip('<qt>'+escape(hit[2])+'</qt>')
            elif hit and hit[0]=="primer":
                primer=self._resolve_primer(hit[1])
                from html import escape
                displayed=hit[1]
                if primer:
                    start,end=getattr(displayed,'_binding_range',(displayed.start,displayed.end))
                    site=f"bases {start+1:,}–{end:,}"+(' across origin' if end>len(self.sequence) else '')
                    details=f"{primer.name} · {primer.length} nt · {site} · {'forward' if displayed.strand==1 else 'reverse'}"
                    bases=getattr(self,'_primer_duplexes',{}).get(id(displayed),())
                    if bases:
                        details+=f" · {sum(b.state=='match' for b in bases)} matching, {sum(b.state=='mismatch' for b in bases)} mismatched, {sum(b.state=='unpaired' for b in bases)} unpaired"
                    details+=' · ordered primer 5′-'+primer.sequence+'-3′'
                    if getattr(displayed,'_hybridization_kind','')=='5prime':details+=' · 5′-only display; 3′ binding not established'
                    details+=' · double-click to edit' if self.core is not None else ' · read-only preview'
                    self.viewport().setToolTip('<qt>'+escape(details)+'</qt>')
                else:self.viewport().setToolTip("")
            elif hit:
                key,index,amino,positions,strand,rect=hit[1]
                dna="".join(self.sequence.seq[pos] for pos in positions)
                if strand<0:dna=dna.translate(COMPLEMENT)
                number=index+1
                if key[0]=="cds":
                    feature=next((f for f,_ in self._coding_tracks if id(f)==key[1]),None)
                    try:number+=int(feature.qualifiers.get("gge_translation_number_start",1))-1 if feature else 0
                    except (TypeError,ValueError):pass
                self.viewport().setToolTip(f"{amino} · residue {number} · coding DNA {dna} · reference bases "+", ".join(str(pos+1) for pos in positions))
            else:self.viewport().setToolTip("")

    def mouseReleaseEvent(self, e: QMouseEvent):
        self._edge_scroll.stop()
        self._dragging = False
        self._protein_drag=False

    def hideEvent(self,event):
        self._edge_scroll.stop();self._dragging=False;self._protein_drag=False;super().hideEvent(event)

    def focusOutEvent(self,event):
        self._edge_scroll.stop();self._dragging=False;self._protein_drag=False;self.viewport().update();super().focusOutEvent(event)

    def mouseDoubleClickEvent(self, e: QMouseEvent):
        if self.sequence is None:
            return
        hit=self._annotation_at(e.position().toPoint())
        if hit:
            if hit[0]=="feature":
                self.select_feature(hit[1],scroll=False)
                self.feature_activated.emit(getattr(hit[1],"_original",hit[1]))
            elif hit[0]=="primer":
                primer=self._select_primer(hit[1],scroll=False)
                if primer is not None:self.primer_activated.emit(primer)
            elif hit[0]=='enzyme':self.set_caret(hit[1])
            elif hit[0]=='enzyme_overflow':self._show_enzyme_overflow(hit[1])
            else:self._choose_protein(hit[1][0],hit[1][1])
            return
        from ui.sequence_selection import compact_positions
        pos=self._pos_at(e.position().toPoint(),clamp_caret=False)
        for feature,_ in self._coding_tracks:
            key=("cds",id(feature));records,_,_=self._protein_records(key)
            for centre,amino,positions in records:
                if pos in positions:
                    self._clear_annotation_selection();self._select_parts(compact_positions(positions));return
        start=pos//3*3
        self.select_range(start,min(len(self.sequence),start+3),scroll=False)

    def wheelEvent(self, e):
        if e.modifiers() & Qt.ControlModifier:
            from ui.sequence_font_controls import resize
            delta=e.angleDelta().y() if not e.angleDelta().isNull() else e.pixelDelta().y()*4
            self._font_wheel_delta=getattr(self,'_font_wheel_delta',0)+delta
            while abs(self._font_wheel_delta)>=120:
                direction=1 if self._font_wheel_delta>0 else -1
                resize(self,direction);self._font_wheel_delta-=120*direction
            e.accept();return
        self._font_wheel_delta=0
        self._cancel_primer_reveal()
        pixel=e.pixelDelta();angle=e.angleDelta()
        horizontal=bool(e.modifiers() & Qt.ShiftModifier) or abs(pixel.x())>abs(pixel.y()) or abs(angle.x())>abs(angle.y())
        if horizontal:
            raw=(pixel.x() or pixel.y()) if not pixel.isNull() else (angle.x() or angle.y())/120*max(24,3*self._cw)
            self.horizontalScrollBar().setValue(round(self.horizontalScrollBar().value()-raw))
            e.accept();return
        vs = self.verticalScrollBar()
        steps = -e.pixelDelta().y() if not e.pixelDelta().isNull() else -e.angleDelta().y()/120*max(24,3*self._ch)
        vs.setValue(int(vs.value() + steps))
        e.accept()

    def contextMenuEvent(self, e):
        point=self.viewport().mapFromGlobal(e.globalPos())
        menu=self._context_menu(point)
        menu.exec(e.globalPos())
        menu.deleteLater()

    def _context_menu(self, point):
        menu = QMenu(self)
        hit=self._annotation_at(point)
        if hit and hit[0]=='enzyme':
            cut=hit[1];text=hit[2]
            menu.addAction('Go to Cut',lambda:self.set_caret(cut))
            menu.addAction('Copy Enzyme Names and Cut',lambda:QApplication.clipboard().setText(text))
            line=self.line_at_view_y(point.y())
            menu.addAction('Review Enzymes on This Line…',lambda:self._show_enzyme_overflow(line))
            menu.addSeparator()
        elif hit and hit[0]=='enzyme_overflow':
            menu.addAction('Review Enzymes on This Line…',lambda:self._show_enzyme_overflow(hit[1]));menu.addSeparator()
        elif hit and hit[0]=="primer":
            primer=self._select_primer(hit[1],scroll=False)
            if primer is not None:
                title=menu.addAction(primer.name);title.setEnabled(False)
                if self.core is None and self._inspection_enabled:menu.addAction("View Primer Details…",lambda:self.primer_activated.emit(primer))
                menu.addAction("Edit Primer…",lambda:self.primer_activated.emit(primer)).setEnabled(self.core is not None)
                menu.addAction("Delete Primer Annotation",self.delete_annotation_selection).setEnabled(self.core is not None)
                menu.addAction("Copy Primer (5′→3′)",lambda:QApplication.clipboard().setText(primer.sequence))
                from core.primers import reverse_complement
                menu.addAction("Copy Primer Reverse Complement",lambda:QApplication.clipboard().setText(reverse_complement(primer.sequence)))
                menu.addSeparator()
        elif hit and hit[0]=="feature":
            feature=getattr(hit[1],"_original",hit[1]);self.select_feature(feature,scroll=False)
            if self.core is None and self._inspection_enabled:menu.addAction("View Feature Details…",lambda:self.feature_activated.emit(feature))
            menu.addAction("Edit Feature…",lambda:self.feature_activated.emit(feature)).setEnabled(self.core is not None)
            menu.addAction("Delete Feature Annotation",self.delete_annotation_selection).setEnabled(self.core is not None)
            menu.addSeparator()
        a_copy = menu.addAction("Copy Amino Acids" if self._protein_selection else "Copy DNA")
        a_copy.setEnabled(bool(self.selected_ranges()))
        a_copy.triggered.connect(self.copy_selection)
        if self._protein_selection:
            menu.addAction("Copy Reference DNA",lambda:QApplication.clipboard().setText(self.selected_text()))
            menu.addAction("Copy Coding DNA (5′→3′)",lambda:QApplication.clipboard().setText(self.selected_coding_dna()))
            menu.addAction("Select Entire Translation",self.select_translation)
            menu.addAction("Export Selected Protein as FASTA…",self._export_selected_protein)
        a_rc = menu.addAction("Copy reverse complement")
        a_rc.setEnabled(bool(self.selected_ranges()))
        a_rc.triggered.connect(self.copy_reverse_complement)
        menu.addSeparator()
        a_all = menu.addAction("Select all")
        a_all.triggered.connect(self.select_all)
        if self._edit_mode:
            menu.addSeparator()
            a_paste = menu.addAction("Paste")
            a_paste.triggered.connect(self.paste)
            a_del = menu.addAction("Delete selection")
            a_del.setEnabled(bool(self.selection()))
            a_del.triggered.connect(self.delete_selection)
        elif self.core is not None:
            menu.addSeparator()
            menu.addAction('Insert / Replace Bases…',lambda:self.edit_requested.emit('',False,-1,-1))
            menu.addAction('Paste…',lambda:self.edit_requested.emit(QApplication.clipboard().text(),False,-1,-1))
            selected=self.selection()
            action=menu.addAction('Delete Selected Bases…',lambda:self.edit_requested.emit('',True,selected[0],selected[1]))
            action.setEnabled(bool(selected) and not self._protein_selection and self._active_feature is None and self._active_primer is None)
        return menu

    def _export_selected_protein(self):
        protein=self.selected_protein()
        if not protein:return
        path,_=QFileDialog.getSaveFileName(self,"Export Selected Protein","protein.fasta","Protein FASTA (*.fasta *.faa)")
        if not path:return
        from pathlib import Path
        name=" ".join((self.sequence.name or "sequence").split())
        try:
            Path(path).write_text(f">{name} selected translation\n"+"\n".join(protein[i:i+60] for i in range(0,len(protein),60))+"\n",encoding="utf-8")
        except OSError as error:
            QMessageBox.warning(self,"Protein Export",str(error))

    # ------------------------------------------------------------------ #
    # Keyboard / editing
    # ------------------------------------------------------------------ #
    def event(self,event):
        if event.type()==QEvent.ShortcutOverride:
            from ui.sequence_font_controls import font_key
            if font_key(event) is not None:event.accept();return True
        return super().event(event)

    def keyPressEvent(self, e: QKeyEvent):
        from ui.sequence_font_controls import font_key,resize
        font_change=font_key(e)
        if font_change is not None:
            if font_change:resize(self,font_change)
            else:self.set_font_size(12)
            e.accept();return
        if self.sequence is None:
            return
        key = e.key()
        mods = e.modifiers()
        n = len(self.sequence.seq)

        if e.matches(QKeySequence.Cut) and self._edit_mode:
            if self.annotation_edit_blocked():return
            self.copy_selection()
            self.delete_selection()
            return
        if e.matches(QKeySequence.Copy):
            self.copy_selection()
            return
        if e.matches(QKeySequence.SelectAll):
            self.select_all()
            return
        if e.matches(QKeySequence.Paste) and self._edit_mode:
            self.paste()
            return
        if e.matches(QKeySequence.Paste) and self.core is not None:
            if not self.annotation_edit_blocked():self.edit_requested.emit(QApplication.clipboard().text(),False,-1,-1)
            return

        if key in (Qt.Key_Up,Qt.Key_Down) and mods==Qt.ControlModifier:
            self.set_line_width(max(10,min(1000,self._bases_per_line+(1 if key==Qt.Key_Up else -1))))
            return
        if self._protein_selection and key in (Qt.Key_Left,Qt.Key_Right) and not mods&(Qt.ControlModifier|Qt.AltModifier):
            track,_,_=self._protein_selection;records,_,strand=self._protein_records(track)
            direction=(1 if key==Qt.Key_Right else -1)*strand
            target=max(0,min(len(records)-1,self._protein_focus+direction))
            self._choose_protein(track,target,bool(mods&Qt.ShiftModifier));self.scroll_to(records[target][0])
            line=records[target][0]//self._bases_per_line
            for cell in self._translation_geometry(line*self._bases_per_line,min(n,(line+1)*self._bases_per_line)):
                if cell[0]==track and cell[1]==target:self.ensure_line_rect_visible(line,cell[-1]);break
            return

        move = None
        if key == Qt.Key_Left:
            move = self._caret - (3 if mods&Qt.AltModifier else 1)
        elif key == Qt.Key_Right:
            move = self._caret + (3 if mods&Qt.AltModifier else 1)
        elif key == Qt.Key_Up:
            move = self._caret - self._bases_per_line
        elif key == Qt.Key_Down:
            move = self._caret + self._bases_per_line
        elif key == Qt.Key_Home:
            move = 0 if mods & Qt.ControlModifier else (self._caret // self._bases_per_line) * self._bases_per_line
        elif key == Qt.Key_End:
            move = n if mods & Qt.ControlModifier else min(n, (self._caret // self._bases_per_line + 1) * self._bases_per_line)
        elif key == Qt.Key_PageUp:
            line=min(self.n_lines-1,self._caret//self._bases_per_line)
            move = self.line_at_content_y(self._line_offsets[line]-self.viewport().height())*self._bases_per_line+self._caret%self._bases_per_line
        elif key == Qt.Key_PageDown:
            line=min(self.n_lines-1,self._caret//self._bases_per_line)
            move = self.line_at_content_y(self._line_offsets[line]+self.viewport().height())*self._bases_per_line+self._caret%self._bases_per_line

        if move is not None:
            self._clear_annotation_selection()
            move = max(0, min(move, n))
            if self._focus_region is not None and not self._focus_region.contains(move,caret=True):
                ranges=self._focus_region.ranges
                move=next((a for a,b in ranges if a>=move),ranges[-1][1]) if move>self._caret else next((b for a,b in reversed(ranges) if b<=move),ranges[0][0])
            if mods & Qt.ShiftModifier:
                self._selection_focus=self._focus_region
                if self._anchor is None:
                    self._anchor = self._caret
                self._sel = (min(self._anchor, move), max(self._anchor, move))
            else:
                self._sel = None
                self._anchor = move
            self._caret = move
            self.scroll_to(move)
            self._emit_selection()
            return

        if key in (Qt.Key_Delete,Qt.Key_Backspace) and not mods & (Qt.ControlModifier|Qt.AltModifier|Qt.MetaModifier) and self.delete_annotation_selection():return
        if not self._edit_mode and self.core is not None and not mods & (Qt.ControlModifier|Qt.AltModifier|Qt.MetaModifier):
            text=e.text().upper()
            if key in (Qt.Key_Delete,Qt.Key_Backspace):
                if self.annotation_edit_blocked():return
                selected=self.selection()
                if selected:start,end=selected
                elif key==Qt.Key_Backspace:start,end=max(0,self._caret-1),self._caret
                else:start,end=self._caret,min(n,self._caret+1)
                if self._focus_region is not None and not selected and not (self._focus_region.contains(start) and self._focus_region.contains(end-1)):
                    self.selection_notice.emit('Focus boundary reached. Close Focus on Region to edit adjacent bases.');return
                if start<end:self.edit_requested.emit('',True,start,end)
                return
            if text and all(ch in 'ACGTNRYSWKMBDHV' for ch in text):
                if not self.annotation_edit_blocked():self.edit_requested.emit(text,False,-1,-1)
                return
        if not self._edit_mode or self.core is None:
            super().keyPressEvent(e)
            return
        if self.annotation_edit_blocked():return

        if key == Qt.Key_Backspace:
            sel = self.selection()
            if sel:
                self.delete_selection()
            elif self._caret > 0:
                self._do(DeleteCommand(self._caret - 1, self._caret), self._caret - 1)
            return
        if key == Qt.Key_Delete:
            sel = self.selection()
            if sel:
                self.delete_selection()
            elif self._caret < n:
                self._do(DeleteCommand(self._caret, self._caret + 1), self._caret)
            return
        text = e.text().upper()
        if text and all(ch in "ACGTNRYSWKMBDHV" for ch in text) and not (mods & Qt.ControlModifier):
            sel = self.selection()
            if sel:
                self._do(ReplaceCommand(sel[0], sel[1], text), sel[0] + len(text))
            else:
                self._do(InsertCommand(self._caret, text), self._caret + len(text))
            return
        super().keyPressEvent(e)

    def _do(self, cmd, caret_after: int):
        self.core.do(cmd)
        self._sel = None
        self._clear_annotation_selection()
        self._anchor = None
        self._caret = max(0, min(caret_after, len(self.sequence.seq)))
        self.scroll_to(self._caret)
        self.caret_moved.emit(self._caret)
        self.flash_position(cmd.position)

    # ------------------------------------------------------------------ #
    def copy_selection(self):
        t = self.selected_protein() if self._protein_selection else self.selected_text()
        if t:
            QApplication.clipboard().setText(t)

    def copy_reverse_complement(self):
        t = self.selected_text()
        if t:
            QApplication.clipboard().setText(t.translate(COMPLEMENT)[::-1])

    def select_all(self):
        if self.sequence is not None:
            if self._focus_region is not None:
                self._clear_annotation_selection();self._select_parts(self._focus_region.ranges)
            else:self.select_range(0, len(self.sequence.seq), scroll=False)

    def paste(self):
        self.paste_text(QApplication.clipboard().text())

    def paste_text(self, text):
        if not self._edit_mode or self.core is None:
            return
        if self.annotation_edit_blocked():return
        from core.sequence import normalize_dna
        try:
            text = normalize_dna(text)
        except ValueError:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Check pasted DNA", "Paste only DNA bases. FASTA headers and other text must be opened as a file.")
            return
        if not text:
            return
        sel = self.selection()
        if sel:
            self._do(ReplaceCommand(sel[0], sel[1], text), sel[0] + len(text))
        else:
            self._do(InsertCommand(self._caret, text), self._caret + len(text))

    def delete_selection(self):
        if self.delete_annotation_selection():return
        if self.annotation_edit_blocked():return
        sel = self.selection()
        if sel and self._edit_mode and self.core is not None:
            self._do(DeleteCommand(sel[0], sel[1]), sel[0])


# ====================================================================== #
class SequenceViewer(QWidget):
    def event(self,event):
        if event.type()==QEvent.ShortcutOverride and event.key()==Qt.Key_3 and event.modifiers()==(Qt.ControlModifier|Qt.AltModifier):
            event.accept();return True
        return super().event(event)

    def keyPressEvent(self,event):
        if event.key()==Qt.Key_3 and event.modifiers()==(Qt.ControlModifier|Qt.AltModifier):
            self._act_three.toggle();event.accept();return
        super().keyPressEvent(event)

    enzyme_review_cut = Signal(int)
    sequence_ready = Signal(object)
    color_mode_changed=Signal(str,bool)
    enzymes_requested=Signal()
    """Toolbar + canvas.  Public API used by the rest of the app."""
    selection_changed = Signal(int, int)
    caret_moved = Signal(int)
    selection_parts_changed = Signal(object)
    feature_selected = Signal(object)
    feature_activated = Signal(object)
    primer_activated = Signal(object)
    primer_selected = Signal(object)
    alignment_requested = Signal()
    msa_requested = Signal()
    coverage_requested = Signal()

    def __init__(self, core=None, parent=None):
        super().__init__(parent)
        self.core = core
        self.sequence = None
        self._build_ui()
        if core is not None:
            self.set_core(core)
        theme.subscribe(self._apply_theme)

    # ------------------------------------------------------------------ #
    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        bar = QWidget()
        bar.setObjectName("seqToolbar")
        ctrl = QHBoxLayout(bar)
        ctrl.setContentsMargins(6, 4, 6, 4)
        ctrl.setSpacing(6)

        self._edit_btn = QToolButton()
        self._edit_btn.setText("✎ Edit")
        self._edit_btn.setCheckable(True)
        self._edit_btn.setToolTip("Toggle edit mode: type A/T/G/C/N to insert, Backspace/Delete to remove (F2)")
        self._edit_btn.toggled.connect(self._toggle_edit)
        ctrl.addWidget(self._edit_btn)

        ctrl.addWidget(QLabel("Go to:"))
        self._goto = QSpinBox()
        self._goto.setRange(1, 99_999_999)
        self._goto.setFixedWidth(90)
        self._goto.setKeyboardTracking(False)
        self._goto.valueChanged.connect(self._on_goto)
        ctrl.addWidget(self._goto)

        self._find = QLineEdit()
        self._find.setPlaceholderText("Find (IUPAC ok, both strands)…")
        self._find.setMinimumWidth(120)
        self._find.setMaximumWidth(250)
        self._find.returnPressed.connect(self._on_find_next)
        self._find.textChanged.connect(self._on_find_changed)
        searchbar=QWidget();searchbar.setObjectName("seqSearchBar")
        self._searchbar=searchbar
        searchrow=QHBoxLayout(searchbar);searchrow.setContentsMargins(6,3,6,3)
        self._search_mode=QComboBox()
        self._search_mode.addItems(["DNA","Protein","Features","Primers","Enzymes","Annotations"])
        self._search_mode.setToolTip("Search DNA, visible translations, feature names, primer names, or the current enzyme set")
        self._search_mode.currentTextChanged.connect(lambda _:self._on_find_changed(self._find.text()))
        searchrow.addWidget(QLabel("Find:"));searchrow.addWidget(self._search_mode)
        self._find.setMaximumWidth(450)
        searchrow.addWidget(self._find,1)
        for title,direction in (("Previous",-1),("Next",1)):
            button=QToolButton();button.setText(title)
            button.clicked.connect(lambda checked=False,direction=direction:self._navigate_find(direction))
            searchrow.addWidget(button)
        self._search_results=[];self._search_index=-1
        for shortcut,direction in (("F3",1),("Shift+F3",-1)):
            action=QAction(self);action.setShortcut(shortcut)
            action.setShortcutContext(Qt.WidgetWithChildrenShortcut)
            action.triggered.connect(lambda checked=False,direction=direction:self._navigate_find(direction))
            self.addAction(action)
        for shortcut,callback in [('Shift+Return',lambda:self._navigate_find(-1)),('Shift+Enter',lambda:self._navigate_find(-1)),('Escape',lambda:(self._searchbar.hide(),self._canvas.setFocus()))]:
            action=QAction(self._find);action.setShortcut(shortcut);action.setShortcutContext(Qt.WidgetShortcut)
            action.triggered.connect(callback);self._find.addAction(action)
        self._find_lbl = QLabel("")
        self._find_lbl.setProperty("role", "dim")
        searchrow.addWidget(self._find_lbl);searchrow.addStretch()
        close_search=QToolButton();close_search.setText('×');close_search.setToolTip('Close Find (Esc)')
        close_search.clicked.connect(lambda:(self._searchbar.hide(),self._canvas.setFocus()));searchrow.addWidget(close_search)
        searchbar.hide()

        self._copy_btn = QToolButton()
        self._copy_btn.setText("Copy")
        self._copy_btn.clicked.connect(self._canvas_copy)
        ctrl.addWidget(self._copy_btn)
        self._select_btn=QToolButton();self._select_btn.setText('Select…');self._select_btn.setToolTip('Select DNA by inclusive base coordinates, including across a circular origin')
        self._select_btn.clicked.connect(self.select_coordinates);ctrl.addWidget(self._select_btn)

        self._opt_btn = QToolButton()
        self._opt_btn.setText("Display ▾")
        self._opt_btn.setPopupMode(QToolButton.InstantPopup)
        menu = QMenu(self._opt_btn)
        self._act_comp = QAction("Show Complement Strand", menu, checkable=True, checked=True)
        self._act_feat = QAction("Show Features", menu, checkable=True, checked=True)
        self._act_enz = QAction("Show Enzymes", menu, checkable=True, checked=True)
        self._act_prim = QAction("Show Primers", menu, checkable=True, checked=True)
        self._act_trans = QAction("Show Translations and ORFs",menu,checkable=True,checked=True)
        self._act_colors = QAction("Show Colors",menu,checkable=True,checked=False)
        self._act_align = QAction("Show Alignment Controls",menu,checkable=True,checked=False)
        self._act_three = QAction("Use 3-Letter Amino Acid Codes",menu,checkable=True,checked=False)
        self._act_minimap = QAction("Show Minimap",menu,checkable=True,checked=True)
        self._act_minimap_preview=QAction('Show Sequence Preview on Minimap Hover',menu,checkable=True,checked=True)
        for action in (self._act_enz,self._act_feat,self._act_prim,self._act_trans,self._act_colors,self._act_align):
            menu.addAction(action);action.toggled.connect(self._apply_options)
        translation_menu=menu.addMenu("Translation and ORF Options")
        self._act_feature_trans=translation_menu.addAction("Translate Annotated Protein Features")
        self._act_feature_trans.setCheckable(True);self._act_feature_trans.setChecked(True)
        self._act_orfs=translation_menu.addAction("Show Open Reading Frames")
        self._act_orfs.setCheckable(True)
        self._frame_actions={}
        frames_menu=translation_menu.addMenu("Reading Frames")
        for frame in (1,2,3,-1,-2,-3):
            action=frames_menu.addAction(f"Frame {frame:+}");action.setCheckable(True)
            action.toggled.connect(self._apply_options);self._frame_actions[frame]=action
        self._act_orfs.toggled.connect(self._apply_options)
        self._act_feature_trans.toggled.connect(self._apply_options)
        translation_menu.addAction("Minimum ORF Length…",self._set_orf_length)
        from smart_tools.genetic_code import available_genetic_codes
        codes=translation_menu.addMenu("Genetic Code")
        self._code_actions={};self._code_group=QActionGroup(self);self._code_group.setExclusive(True)
        self._genetic_code=1
        for table_id,name in available_genetic_codes():
            action=codes.addAction(f"{table_id}. {name}");action.setCheckable(True);action.setChecked(table_id==1)
            self._code_group.addAction(action);self._code_actions[table_id]=action
            action.triggered.connect(lambda checked=False,value=table_id:self._set_genetic_code(value))
        self._act_alternative_starts=translation_menu.addAction("Use Genetic-Code Alternative Starts for ORFs")
        self._act_alternative_starts.setCheckable(True);self._act_alternative_starts.toggled.connect(self._apply_options)
        self._act_auto_frame=translation_menu.addAction("Show +1 Translation Across Entire Sequence")
        self._act_auto_frame.setCheckable(True);self._act_auto_frame.setChecked(True)
        self._act_auto_frame.toggled.connect(self._apply_options)
        menu.addSeparator();menu.addAction(self._act_comp);self._act_comp.toggled.connect(self._apply_options)
        widths=menu.addMenu("Use Fixed Line Width")
        self._width_group=QActionGroup(self);self._width_group.setExclusive(True)
        for label,width in [("Fit to Window",None),("50 bases",50),("60 bases",60),("70 bases",70),("80 bases",80),("100 bases",100)]:
            action=widths.addAction(label);action.setCheckable(True);action.setChecked(width is None)
            action.setData(width or 0)
            self._width_group.addAction(action)
            action.triggered.connect(lambda checked=False,w=width:self._canvas.set_line_width(w))
        menu.addAction(self._act_three);self._act_three.toggled.connect(self._apply_options)
        menu.addAction(self._act_minimap);self._act_minimap.toggled.connect(self._apply_options)
        menu.addAction(self._act_minimap_preview);self._act_minimap_preview.toggled.connect(self._apply_options)
        self._font_menu=menu.addMenu('Font Size')
        from ui.sequence_font_controls import fill_menu
        self._font_menu.aboutToShow.connect(lambda:fill_menu(self._font_menu,lambda:self._canvas))
        self._act_grouped=menu.addAction('Group Bases in Tens');self._act_grouped.setCheckable(True)
        self._act_grouped.toggled.connect(lambda grouped:self._canvas.set_base_groups(grouped))
        self._orf_minimum=75
        self._orf_only=False;self._orf_require_start=True
        self._opt_btn.setMenu(menu)
        self._view_bar=QWidget();self._view_bar.setObjectName('sequenceToolbar')
        view_row=QHBoxLayout(self._view_bar);view_row.setContentsMargins(6,3,6,3);view_row.addStretch();view_row.addWidget(self._opt_btn)

        self._translation_btn=QToolButton()
        self._translation_btn.setText("Translations: Whole +1 ▾")
        self._translation_btn.setPopupMode(QToolButton.InstantPopup)
        self._translation_btn.setToolTip("Whole-sequence reading frames and annotated protein translations are independent. A frame translation is not evidence of a protein-coding gene.")
        self._translation_menu=QMenu(self._translation_btn)
        self._translation_mode_group=QActionGroup(self);self._translation_mode_group.setExclusive(True)
        self._translation_mode_actions={}
        self._translation_presets={
            "Annotated Features Only":(),
            "Frame +1 Only":(1,),"Frame +2 Only":(2,),"Frame +3 Only":(3,),
            "Frame -1 Only":(-1,),"Frame -2 Only":(-2,),"Frame -3 Only":(-3,),
            "Top 3 Frames":(1,2,3),"Bottom 3 Frames":(-1,-2,-3),
            "All 6 Frames":(1,2,3,-1,-2,-3)}
        from .sequence_display_controls import orfs_only,orf_summary,translation_options
        orf_action=self._translation_menu.addAction("ORFs Only",lambda:orfs_only(self))
        orf_action.setCheckable(True);self._translation_mode_group.addAction(orf_action)
        self._translation_mode_actions["ORFs Only"]=orf_action
        for label,frames in self._translation_presets.items():
            action=self._translation_menu.addAction(label,lambda checked=False,value=frames:self._set_translation_frames(value))
            action.setCheckable(True);action.setChecked(label=="Frame +1 Only")
            self._translation_mode_group.addAction(action);self._translation_mode_actions[label]=action
        self._translation_menu.addSeparator()
        self._translation_menu.addAction("ORF Summary…",lambda:orf_summary(self))
        self._translation_menu.addAction("Translation Options…",lambda:translation_options(self))
        self._translation_menu.addAction(self._act_feature_trans)
        self._translation_menu.addAction(self._act_three)
        self._translation_btn.setMenu(self._translation_menu)
        ctrl.addWidget(self._translation_btn)
        self._translation_btn.hide()  # The same choices remain in Display and the translation rail menu.

        ctrl.addSpacing(6)
        self._sel_label = QToolButton();self._sel_label.setAutoRaise(True);self._sel_label.clicked.connect(self.select_coordinates)
        self._sel_label.setSizePolicy(QSizePolicy.Expanding,QSizePolicy.Fixed);self._sel_label.setMinimumWidth(80)
        self._sel_label.setToolTip('Click to select a range of bases')
        self._sel_label.setProperty("role", "dim")
        ctrl.addWidget(self._sel_label,1)
        self._info_label = QLabel("")
        self._info_label.setSizePolicy(QSizePolicy.Preferred,QSizePolicy.Preferred);self._info_label.setMinimumWidth(55);self._info_label.setMaximumWidth(300)
        self._info_label.setProperty("role", "dim")
        ctrl.addWidget(self._info_label)
        layout.addWidget(bar)
        layout.addWidget(self._view_bar)
        layout.addWidget(searchbar)

        self._canvas = _SeqCanvas()
        self._canvas.set_base_groups(False)
        from ui.sequence_navigation import SequenceRuler
        self._canvas._ruler=SequenceRuler(self._canvas)
        from ui.sequence_line_controls import SequenceLineControls
        self._line_controls=SequenceLineControls(self,widths)
        view_row.insertWidget(1,self._line_controls.wrap);view_row.insertWidget(2,self._line_controls.fixed)
        self._canvas.selection_changed.connect(self._on_selection)
        self._canvas.caret_moved.connect(self._on_caret)
        self._canvas.selection_parts_changed.connect(self.selection_parts_changed.emit)
        self._canvas.feature_selected.connect(self.feature_selected.emit)
        self._canvas.feature_activated.connect(self.feature_activated.emit)
        self._canvas.primer_activated.connect(self.primer_activated.emit)
        self._canvas.primer_selected.connect(self.primer_selected.emit)
        self._canvas.selection_notice.connect(self._sel_label.setText)
        self._canvas.enzyme_review_cut.connect(self.enzyme_review_cut.emit)
        self._canvas.edit_requested.connect(lambda text,delete,start,end:self.review_bases(text,delete=delete,start=None if start<0 else start,end=None if end<0 else end))
        self._side_rail=QFrame();rail_layout=QVBoxLayout(self._side_rail)
        rail_layout.setContentsMargins(3,4,3,4);rail_layout.setSpacing(2)
        self._rail_buttons=[]
        from .sequence_display_controls import build_menus
        self._sidebar_menus=build_menus(self);self._sidebar_arrows={}
        for key,action in [("enzymes",self._act_enz),("features",self._act_feat),("primers",self._act_prim),("translations",self._act_trans),("colors",self._act_colors),("alignments",self._act_align)]:
            button=QToolButton();button.setDefaultAction(action);button.setFixedSize(26,26)
            button.setToolButtonStyle(Qt.ToolButtonIconOnly)
            button.setProperty("displayKind",key);self._rail_buttons.append(button)
            row=QHBoxLayout();row.setContentsMargins(0,0,0,0);row.setSpacing(0);row.addWidget(button)
            if key in self._sidebar_menus:
                arrow=QToolButton();arrow.setArrowType(Qt.DownArrow);arrow.setFixedSize(12,26)
                arrow.setStyleSheet("QToolButton {padding:0px; border:0px;} QToolButton::menu-indicator {image:none; width:0px;}")
                arrow.setToolTip(action.text()+" options");arrow.setPopupMode(QToolButton.InstantPopup)
                arrow.setMenu(self._sidebar_menus[key]);row.addWidget(arrow);self._sidebar_arrows[key]=arrow
            rail_layout.addLayout(row)
        rail_layout.addStretch()
        self._find_button=QToolButton();self._find_button.setFixedSize(28,28);self._find_button.setToolTip('Find (Ctrl+F)');self._find_button.setAccessibleName('Find in sequence');self._find_button.clicked.connect(self.focus_find);rail_layout.addWidget(self._find_button)
        self._focus_button=QToolButton();self._focus_button.setFixedSize(28,28);self._focus_button.setToolTip('Focus Sequence on Region (Ctrl+Alt+Z)');self._focus_button.setAccessibleName('Focus Sequence on Region');self._focus_button.clicked.connect(self.focus_region);rail_layout.addWidget(self._focus_button)
        from ui.sequence_minimap import SequenceMinimap
        self._minimap=SequenceMinimap(self._canvas)
        self._minimap.position_clicked.connect(self.goto)
        self._minimap.viewport_requested.connect(self._canvas.scroll_overview_to)
        body=QHBoxLayout();body.setContentsMargins(0,0,0,0);body.setSpacing(0)
        body.addWidget(self._side_rail);body.addWidget(self._canvas,1)
        body_widget=QWidget();body_widget.setLayout(body)
        from ui.read_alignment_view import ReadAlignmentView
        self._read_alignment=ReadAlignmentView()
        self._read_alignment.position_requested.connect(self.goto)
        self._read_split=QSplitter(Qt.Vertical)
        self._read_split.addWidget(body_widget);self._read_split.addWidget(self._read_alignment)
        self._read_split.setChildrenCollapsible(False)
        self._read_split.setSizes([500,220])
        layout.addWidget(self._read_split,1)
        self._read_alignment.hide()
        self._canvas.verticalScrollBar().valueChanged.connect(
            lambda _:self._read_alignment.set_position(self._canvas.first_visible_line()*self._canvas._bases_per_line))
        self._alignment_controls=QFrame();alignment_layout=QHBoxLayout(self._alignment_controls)
        alignment_layout.addWidget(QLabel("Reference comparison"))
        align=QPushButton("Align to Reference…");align.clicked.connect(self.alignment_requested.emit)
        multiple=QPushButton("Multiple Sequence Alignment…");multiple.clicked.connect(self.msa_requested.emit)
        coverage=QPushButton("Read Coverage…");coverage.clicked.connect(self.coverage_requested.emit)
        alignment_layout.addWidget(align);alignment_layout.addWidget(multiple);alignment_layout.addWidget(coverage);alignment_layout.addStretch()
        remove=QPushButton("Clear aligned reads");remove.clicked.connect(self.clear_read_alignment)
        alignment_layout.addWidget(remove)
        layout.addWidget(self._alignment_controls);self._alignment_controls.hide()
        layout.removeWidget(bar)
        layout.addWidget(self._minimap)
        from ui.sequence_focus import SequenceFocusControls
        self._focus_controls=SequenceFocusControls(self);layout.addWidget(self._focus_controls)
        layout.addWidget(bar)

        self._loading = QLabel("Loading…", self._canvas)
        self._loading.setAlignment(Qt.AlignCenter)
        self._loading.hide()
        self._apply_theme()

    def _apply_theme(self):
        from ui.view_icons import view_icon
        self._view_bar.setStyleSheet(f"#sequenceToolbar {{ background: {theme.c('toolbar_bg')}; border-bottom: 1px solid {theme.c('border')}; }}")
        theme.refresh_widget(self._view_bar)
        for button in self._rail_buttons:
            button.defaultAction().setIcon(view_icon(button.property("displayKind")))
        self._find_button.setIcon(view_icon('search'))
        self._focus_button.setIcon(view_icon('zoom_in'))
        toolbar=self.findChild(QWidget, "seqToolbar")
        toolbar.setStyleSheet(
            f"#seqToolbar {{ background: {theme.c('toolbar_bg')}; border-bottom: 1px solid {theme.c('border')}; }}")
        theme.refresh_widget(toolbar)
        self._loading.setStyleSheet(
            f"background: {theme.c('surface')}; color: {theme.c('text_dim')}; font-size: 14px;")

    # ------------------------------------------------------------------ #
    def set_core(self, core):
        self.core = core
        self._canvas.set_core(core)

    def set_sequence(self, seq):
        self._read_alignment.clear()
        self._minimap.hide_preview()
        self.sequence = seq
        single=seq is not None and seq.file_metadata.get('strandedness')=='single'
        previous=getattr(self,'_single_strand_display',False)
        if single and not previous:
            self._double_strand_display=(self._act_comp.isChecked(),self._act_enz.isChecked())
        self._single_strand_display=single
        self._act_comp.setEnabled(not single);self._act_enz.setEnabled(not single)
        if single:
            self._act_comp.setChecked(False);self._act_enz.setChecked(False)
        elif previous:
            complement,enzymes=self._double_strand_display
            self._act_comp.setChecked(complement);self._act_enz.setChecked(enzymes)
        if seq is not None:
            self._goto.setMaximum(max(1, len(seq) + 1))
        if seq and len(seq.seq) > LARGE_SEQ:
            # Show "Loading…" and defer the actual (cheap) layout to the next event loop turn
            self._loading.resize(self._canvas.size())
            self._loading.show()
            self._loading.raise_()
            QTimer.singleShot(30, lambda: self._finish_set(seq))
        else:
            self._finish_set(seq)

    def _finish_set(self, seq):
        if seq is not self.sequence:return
        self._canvas.set_sequence(seq)
        self._on_find_changed(self._find.text())
        self._loading.hide()
        self._update_info()
        self._minimap.update()

        self.sequence_ready.emit(seq)

    def sequence_edited(self, edit_pos: int | None = None):
        if self._read_alignment.reference!=(self.sequence.seq if self.sequence else ''):
            saved=self.sequence.workspace.get('read_alignment') if self.sequence else None
            if saved:self.set_read_alignment(saved)
            else:self._read_alignment.clear()
        self._canvas.sequence_edited(edit_pos)
        self._goto.setMaximum(max(1, len(self.sequence) + 1) if self.sequence is not None else 1)
        self._on_find_changed(self._find.text())
        self._update_info()

    def annotations_changed(self):
        self._canvas.annotations_changed()
        self._on_find_changed(self._find.text())
        self._update_info()

    def set_enzyme_sites(self, sites: list):
        self._canvas.set_enzyme_sites(sites)
        self._on_find_changed(self._find.text())

    def review_enzyme_line(self):
        canvas=self._canvas
        if canvas.sequence is not None and len(canvas.sequence):
            line=min(canvas.caret(),len(canvas.sequence)-1)//canvas._bases_per_line
            canvas._show_enzyme_overflow(line)

    def review_enzyme_document(self):
        if self._canvas.sequence is None or not len(self._canvas.sequence):
            QMessageBox.information(self,'Enzyme Review','Open a DNA sequence first.');return
        self._canvas._show_enzyme_overflow(None)

    def _update_info(self):
        if self.sequence is None:
            self._info_label.setText("")
            return
        n = len(self.sequence.seq)
        warnings=self._canvas.translation_warnings
        unit='bases' if self.sequence.file_metadata.get('strandedness')=='single' else 'bp'
        self._info_label.setText(f"{n:,} {unit}"+(f" | {len(warnings)} CDS translations unavailable" if warnings else ""))
        self._info_label.setToolTip("\n".join(warnings))
        self._act_feature_trans.setToolTip("\n".join(warnings) if warnings else "CDS transl_table qualifiers override the selected default genetic code")

    # ------------------------------------------------------------------ #
    def _toggle_edit(self, on: bool):
        self._canvas.set_edit_mode(on)
        actual=self._canvas.is_edit_mode()
        self._edit_btn.blockSignals(True);self._edit_btn.setChecked(actual);self._edit_btn.blockSignals(False)
        self._edit_btn.setText("✎ Editing" if actual else "✎ Edit")

    def toggle_edit_mode(self):
        self._edit_btn.toggle()

    def is_edit_mode(self) -> bool:
        return self._canvas.is_edit_mode()

    def _set_orf_length(self):
        value,ok=QInputDialog.getInt(self,"Minimum ORF length","Minimum amino acids (including terminal stop):",self._orf_minimum//3,2,10000)
        if ok:self._orf_minimum=value*3;self._apply_options()

    def _set_genetic_code(self,table_id):
        self._genetic_code=table_id;self._apply_options()

    def _set_translation_frames(self,frames):
        # Apply a preset in one refresh, keeping annotated proteins alongside it.
        self._orf_only=False
        self._act_orfs.blockSignals(True);self._act_orfs.setChecked(False);self._act_orfs.blockSignals(False)
        self._act_trans.blockSignals(True);self._act_trans.setChecked(True);self._act_trans.blockSignals(False)
        self._act_auto_frame.blockSignals(True);self._act_auto_frame.setChecked(False);self._act_auto_frame.blockSignals(False)
        if not frames:
            self._act_feature_trans.blockSignals(True);self._act_feature_trans.setChecked(True);self._act_feature_trans.blockSignals(False)
        for frame,action in self._frame_actions.items():
            action.blockSignals(True);action.setChecked(frame in frames);action.blockSignals(False)
        self._apply_options()

    def _apply_options(self):
        if not hasattr(self,"_canvas"):return
        if getattr(self,'_single_strand_display',False):
            for action in (self._act_comp,self._act_enz):
                blocked=action.blockSignals(True);action.setChecked(False);action.blockSignals(blocked)
        self._canvas.set_options(complement=self._act_comp.isChecked(),features=self._act_feat.isChecked(),
            enzymes=self._act_enz.isChecked(),primers=self._act_prim.isChecked(),refresh=False)
        enabled=self._act_trans.isChecked()
        self._canvas.set_extended_options(translations=enabled and (self._act_feature_trans.isChecked() or self._orf_only),
            orfs=enabled and self._act_orfs.isChecked(),frames=[frame for frame,action in self._frame_actions.items() if enabled and action.isChecked()],
            colors=self._act_colors.isChecked(),three_letter=self._act_three.isChecked(),min_orf=self._orf_minimum,
            table_id=self._genetic_code,alternative_starts=self._act_alternative_starts.isChecked(),auto_frame=enabled and self._act_auto_frame.isChecked(),
            orf_only=enabled and self._orf_only,require_start=self._orf_require_start)
        self.color_mode_changed.emit(self._canvas._color_mode,self._act_colors.isChecked())
        self._update_info()
        if hasattr(self,"_translation_btn"):
            frames=self._canvas._visible_frames
            title=("Off" if not enabled else "ORFs Only" if self._orf_only else "Whole +1" if frames=={1} else
                "Top 3" if frames=={1,2,3} else "Bottom 3" if frames=={-1,-2,-3} else
                "All 6" if len(frames)==6 else "Features Only" if not frames else "Custom")
            self._translation_btn.setText(f"Translations: {title} ▾")
            active="ORFs Only" if self._orf_only else next((label for label,value in self._translation_presets.items() if set(value)==frames),None)
            for label,action in self._translation_mode_actions.items():action.setChecked(enabled and label==active)
        self._alignment_controls.setVisible(self._act_align.isChecked())
        self._read_alignment.setVisible(self._act_align.isChecked())
        self._minimap.setVisible(self._act_minimap.isChecked())
        self._minimap.set_preview_enabled(self._act_minimap_preview.isChecked())
        self._minimap.update()

        self._on_find_changed(self._find.text())

    def _on_goto(self, pos: int):
        self._canvas.set_caret(pos - 1)
        self._canvas.flash_position(pos - 1)

    def _on_find_changed(self, text: str):
        from ui.sequence_selection import compact_positions,feature_ranges
        self._search_results=[];self._search_index=-1
        self._canvas.set_find_hits([])
        text=text.strip().upper();mode=self._search_mode.currentText()
        self._find.setPlaceholderText({"DNA":"DNA pattern (IUPAC, both strands)…",
            "Protein":"Exact single-letter peptide in visible translations…",
            "Features":"Feature name…","Primers":"Primer name…","Enzymes":"Enzyme name (current enzyme set)…","Annotations":"Enzyme, feature or primer name…"}[mode])
        if not text or self.sequence is None:
            self._find_lbl.setText("");return
        allowed="ACGTNRYSWKMBDHV" if mode=="DNA" else "ACDEFGHIKLMNPQRSTVWYBXZJUO*"
        if mode in ("DNA","Protein") and any(base not in allowed for base in text):
            self._find_lbl.setText("DNA letters only" if mode=="DNA" else "Use single-letter amino acids");return
        n=len(self.sequence)
        if mode=="DNA":
            for a,b,strand in self.sequence.find_pattern(text,both_strands=True):
                ranges=[(a,min(b,n))]+([(0,b-n)] if b>n else [])
                self._search_results.append(("DNA",(a,b,strand),ranges))
        elif mode=="Protein":
            canvas=self._canvas
            keys=[("cds",id(feature)) for feature,_ in canvas._coding_tracks] if canvas._show_translations else []
            keys.extend(("frame",frame) for frame in sorted(canvas._visible_frames))
            for key in keys:
                records,_,strand=canvas._protein_records(key)
                peptide="".join(record[1] for record in records);start=0
                while (start:=peptide.find(text,start))>=0:
                    last=start+len(text)-1
                    ranges=compact_positions(pos for record in records[start:last+1] for pos in record[2])
                    self._search_results.append(("Protein",(key,start,last),ranges));start+=1
        if mode in ("Features","Annotations"):
            for feature in self.sequence.features:
                if text in feature.label.upper():self._search_results.append(("Feature",feature,feature_ranges(feature,n)))
        if mode in ("Enzymes","Annotations"):
            for site in self._canvas._enzyme_sites:
                if text in site.enzyme.upper():
                    a=site.position;b=a+len(site.recognition)
                    ranges=[(a,min(b,n))]+([(0,b-n)] if b>n else [])
                    self._search_results.append(("Enzyme",site,ranges))
        if mode in ("Primers","Annotations"):
            for primer in self.sequence.primers:
                if text in primer.name.upper():
                    ranges=([(primer.start,min(primer.end,n))]+([(0,primer.end-n)] if primer.end>n else [])) if primer.is_bound else []
                    self._search_results.append(("Primer",primer,ranges))
        self._canvas.set_find_hits([interval for _,_,ranges in self._search_results for interval in ranges])
        self._find_lbl.setText(f"{len(self._search_results)} hits"+(" · visible translations" if mode=="Protein" else ""))

    def _on_find_next(self):
        self._navigate_find(1)

    def _navigate_find(self,direction):
        if not self._search_results:return
        self._search_index=((self._search_index+direction)%len(self._search_results)
                            if self._search_index>=0 else (0 if direction>0 else len(self._search_results)-1))
        kind,data,ranges=self._search_results[self._search_index];canvas=self._canvas
        if kind=="Protein":
            key,first,last=data
            canvas._clear_annotation_selection();canvas._choose_protein(key,first);canvas._choose_protein(key,last,True)
        elif kind=="Feature":canvas.select_feature(data,scroll=False)
        elif kind=="Primer" and data.is_bound:canvas._select_primer(data)
        else:
            canvas._clear_annotation_selection();canvas._select_parts(ranges)
        if ranges and kind!="Primer":canvas.scroll_to(ranges[0][0])
        detail=(" · reverse strand" if kind=="DNA" and data[2]<0 else "")
        if kind=="Primer" and not data.is_bound:detail=" · no binding site"
        self._find_lbl.setText(f"{self._search_index+1} / {len(self._search_results)}{detail}")

    def _canvas_copy(self):
        self._canvas.copy_selection()
        protein=self._canvas.selected_protein()
        t = protein or self._canvas.selected_text()
        if t:
            unit='bases' if self.sequence is not None and self.sequence.file_metadata.get('strandedness')=='single' else 'bp'
            self._sel_label.setText(f"Copied {len(t):,} {'aa' if protein else unit}")

    def _on_selection(self, start: int, end: int):
        parts=self._canvas.selected_ranges();protein=self._canvas.selected_protein()
        unit='bases' if self.sequence is not None and self.sequence.file_metadata.get('strandedness')=='single' else 'bp'
        if protein:
            self._sel_label.setText(f"Selected {len(protein):,} aa · {sum(b-a for a,b in parts):,} {unit}")
        elif len(parts)>1:
            if len(parts)==2 and self.sequence.is_circular and parts[0][1]==len(self.sequence) and parts[1][0]==0:
                self._sel_label.setText(f'Selected {parts[0][0]+1:,}–{parts[1][1]:,} · {sum(b-a for a,b in parts):,} {unit} across origin')
            else:self._sel_label.setText(f"Selected {sum(b-a for a,b in parts):,} {unit} in {len(parts)} regions")
        elif end > start:
            self._sel_label.setText(f"Selected {start + 1:,}–{end:,} · {end-start:,} {unit}")
        else:
            self._sel_label.setText(f"Position {start + 1:,}")
        if parts and not protein:
            key=(id(self.sequence.seq),tuple(parts))
            if getattr(self,'_gc_key',None)!=key:
                self._gc_key=key;dna=self._canvas.selected_text();resolved=sum(dna.count(base) for base in 'ACGT')
                self._gc_text=f' · {100*(dna.count("G")+dna.count("C"))/resolved:.0f}% GC'+(' of A/C/G/T' if resolved!=len(dna) else '') if resolved else ''
            self._sel_label.setText(self._sel_label.text()+self._gc_text)
        region=self._canvas._focus_region
        if region is not None and parts:
            visible=sum(d-c for a,b in parts for c,d in region.intersections(a,b));total=sum(b-a for a,b in parts)
            if visible<total:self._sel_label.setText(self._sel_label.text()+(' · outside focus' if not visible else ' · extends beyond focus'))
        self._sel_label.setToolTip(self._sel_label.text()+'\nClick to select a range of bases')
        self.selection_changed.emit(start, end)

    def focus_find(self):
        self._searchbar.show();self._find.setFocus();self._find.selectAll()

    def select_coordinates(self):
        from ui.sequence_navigation import select_coordinates
        select_coordinates(self)

    def _on_caret(self, pos: int):
        self._goto.blockSignals(True)
        self._goto.setValue(pos + 1)
        self._goto.blockSignals(False)
        self._read_alignment.set_position(pos)
        self.caret_moved.emit(pos)

    def set_read_alignment(self, result):
        if self.sequence is None: return
        from copy import deepcopy
        from core.workspace_state import reference_hash,validate_workspace
        state=dict(reference_sha256=reference_hash(self.sequence.seq),caret=min(max(0,self.caret()),len(self.sequence)),ranges=[],read_alignment=deepcopy(result))
        validate_workspace(state,self.sequence.seq)
        self._read_alignment.set_result(self.sequence.seq,result)
        self.sequence.workspace=state
        self._act_align.setChecked(True)
        self._read_alignment.set_position(self.caret())
        self._read_split.setSizes([360,300])

    def clear_read_alignment(self):
        if hasattr(self,"_read_alignment"):self._read_alignment.clear()
        if self.sequence is not None:self.sequence.workspace.pop('read_alignment',None)

    # ------------------------------------------------------------------ #
    # Public helpers used by other panels
    # ------------------------------------------------------------------ #
    def get_selected_text(self) -> str:
        return self._canvas.selected_text()

    def get_selected_range(self) -> tuple[int, int] | None:
        return self._canvas.selection()

    def select_range(self, start: int, end: int):
        self._canvas.select_range(start, end)

    def select_feature(self,feature):
        self._canvas.select_feature(feature)

    def get_selected_ranges(self):
        return self._canvas.selected_ranges()

    def goto(self, pos: int):
        self._canvas.set_caret(pos)
        self._canvas.flash_position(pos)

    def highlight(self, start: int | None, end: int | None = None):
        self._canvas.set_highlight(start, end)

    def caret(self) -> int:
        return self._canvas.caret()

    def canvas(self) -> _SeqCanvas:
        return self._canvas

    def review_bases(self,text='',**options):
        from ui.insert_bases_dialog import review_edit
        return review_edit(self,text,**options)

    def focus_region(self):self._focus_controls.toggle()
