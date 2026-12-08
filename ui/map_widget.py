"""Circular / linear plasmid maps with independent rendering and artwork."""

from __future__ import annotations
import math
from typing import Optional

from PySide6.QtWidgets import QWidget, QToolTip, QToolButton, QMenu, QHBoxLayout, QVBoxLayout
from PySide6.QtCore import Qt, QRectF, QPointF, Signal, QTimer, QPoint, QVariantAnimation, QEasingCurve,QEvent
from PySide6.QtGui import (
    QPainter, QPen, QBrush, QColor, QFont, QPainterPath, QFontMetrics,
    QMouseEvent, QWheelEvent, QAction,
)

import ui.theme as theme
from core.features import Feature


def _primer_fwd_color():
    return theme.c("primer_fwd")


def _primer_rev_color():
    return theme.c("primer_rev")


class MapCanvas(QWidget):
    primer_pick_requested = Signal(object)
    enzyme_pick_requested = Signal(str, object)
    feature_clicked = Signal(object)          # Feature | None
    feature_double_clicked = Signal(object)
    position_clicked = Signal(int)            # bp on backbone click
    region_selected = Signal(int, int)
    ranges_requested = Signal(object)
    selection_changed = Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.sequence = None
        self._zoom = 1.0
        self._zoom_target = 1.0
        self._zoom_anchor = None
        self._zoom_animation = QVariantAnimation(self)
        from ui import motion
        self._zoom_animation.setDuration(motion.duration('map_zoom'))
        self._zoom_animation.setEasingCurve(QEasingCurve.OutCubic)
        self._zoom_animation.valueChanged.connect(self._set_animated_zoom)
        self._zoom_animation.finished.connect(self._finish_zoom)
        motion.subscribe(self._on_motion_changed)
        self._rotation = 0.0
        self._pan = QPointF(0, 0)
        self._drag_start = None
        self._drag_moved = False
        self._hovered_feature: Feature | None = None
        self._selected_feature: Feature | None = None
        self._enzyme_sites: list = []                  # CutSite list
        self._selection: tuple[int, int] | None = None
        self._selection_parts=[]
        self._details_rect=QRectF();self._details_press=False
        self._selection_gesture=None;self._range_anchor_parts=[]
        self._flash_pos: int | None = None
        self._flash_alpha = 0.0
        self._hint_animation = QVariantAnimation(self)
        self._hint_animation.setStartValue(1.0);self._hint_animation.setEndValue(0.0)
        self._hint_animation.setEasingCurve(QEasingCurve.InCubic)
        self._hint_animation.valueChanged.connect(self._set_hint_alpha)
        self._hint_animation.finished.connect(self._end_flash)
        self._show_features = True
        self._show_enzymes = True
        self._show_primers = True
        self._show_labels = True
        self._color_mode="Nucleotide Colors";self._show_colors=False
        self._view_mode = "auto"    # auto | circular | linear
        self._label_rects: list[tuple[QRectF, Feature]] = []
        self._pending_labels: list[dict] = []
        self._primer_label_hits=[]
        self.preparation_picking=False
        self._enzyme_label_hits=[]
        self._enzyme_marker_hits=[]
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setMinimumSize(320, 320)
        theme.subscribe(self.update)

    # ------------------------------------------------------------------ #
    # Public API
    # ------------------------------------------------------------------ #
    def set_sequence(self, seq):
        self._zoom_animation.stop();self._zoom_anchor=None;self._end_flash()
        self._details_rect=QRectF();self._details_press=False
        self._selection_gesture=None;self._drag_start=None;self._drag_moved=False;self._range_anchor_parts=[]
        self._enzyme_label_hits=[];self._enzyme_marker_hits=[]
        self.sequence = seq
        self._rotation = 0.0
        self._zoom = 1.0
        self._zoom_target = 1.0
        self._pan = QPointF(0, 0)
        self._selected_feature = None
        self._hovered_feature = None
        self._selection = None
        self._selection_parts=[]
        self.update()

    def refresh(self):
        # keep selection object identity if still present
        self._selected_feature=self._owned_feature(self._selected_feature)
        old_hover=self._hovered_feature;self._hovered_feature=self._owned_feature(old_hover)
        if old_hover is not None and self._hovered_feature is None:QToolTip.hideText()
        self.update()

    def _owned_feature(self,feature):
        from ui.map_feature_geometry import original_feature
        original=original_feature(feature)
        return original if self.sequence is not None and any(f is original for f in self.sequence.features) else None

    def set_color_mode(self,mode,enabled):
        self._color_mode=mode;self._show_colors=enabled;self.update()

    def _color_regions(self):
        if not self._show_colors or self.sequence is None:return []
        if self._color_mode=="Custom DNA Colors":return self.sequence.dna_colors
        if self._color_mode=="History Colors":return self.sequence.history_colors
        return []

    def _effective_primers(self):
        from core.hybridization import display_primers
        try:return display_primers(self.sequence,split=True)
        except ValueError:return []

    def set_enzyme_sites(self, sites: list):
        self._enzyme_sites = list(sites)
        self._enzyme_label_hits=[];self._enzyme_marker_hits=[]
        self.update()

    def set_selection(self, start: int | None, end: int | None = None):
        self._selection_parts=[]
        if start is None or end is None or end <= start:
            self._selection = None
        else:
            self._selection = (start, end)
        if self._selection_gesture is None:self._range_anchor_parts=[self._selection] if self._selection else []
        self.update()

    def set_selection_parts(self,parts):
        self._selection=None
        n=len(self.sequence) if self.sequence is not None else 0
        self._selection_parts=[(a,b) for a,b in parts if 0<=a<b<=n]
        if self._selection_gesture is None:self._range_anchor_parts=list(self._selection_parts)
        if len(self._selection_parts)==1:
            self._selection=self._selection_parts[0];self._selection_parts=[]
        self.update()

    def select_feature(self, feat: Feature | None):
        self._selected_feature = self._owned_feature(feat)
        self.update()

    def flash(self, pos: int):
        from ui import motion
        self._hint_animation.stop()
        if motion.reduced() or self.sequence is None or not len(self.sequence):
            self._end_flash();return
        self._flash_pos = max(0,min(len(self.sequence)-1,int(pos)))
        self._flash_alpha = 1.0
        self._hint_animation.setDuration(motion.duration('map_hint'))
        self._hint_animation.start();self.update()

    def _set_hint_alpha(self,value):
        self._flash_alpha=float(value);self.update()

    def _end_flash(self):
        self._hint_animation.stop();self._flash_pos=None;self._flash_alpha=0.0;self.update()

    def set_display(self, features=None, enzymes=None, primers=None, labels=None):
        if features is not None:
            self._show_features = features
            if not features and self._hovered_feature is not None:
                self._hovered_feature=None;QToolTip.hideText()
        if enzymes is not None:
            self._show_enzymes = enzymes
        if primers is not None:
            self._show_primers = primers
        if labels is not None:
            self._show_labels = labels
        self.update()

    def set_view_mode(self, mode: str):
        self._view_mode = mode
        self._enzyme_label_hits=[];self._enzyme_marker_hits=[]
        self.update()

    def rotate(self, degrees: float):
        self._rotation = (self._rotation + degrees) % 360
        self.update()

    def zoom(self, factor: float, anchor=None):
        if not math.isfinite(factor) or factor <= 0:return
        target=max(0.3,min(6.0,self._zoom_target*factor))
        if abs(target-self._zoom_target)<1e-6:return
        self._zoom_target=target;self._zoom_animation.stop()
        self._zoom_anchor=(QPointF(anchor),self._zoom,QPointF(self._pan),self.is_circular_view) if anchor is not None else None
        self._zoom_animation.setStartValue(self._zoom);self._zoom_animation.setEndValue(target)
        self._zoom_animation.start()

    def _set_animated_zoom(self,value):
        zoom=float(value)
        if self._zoom_anchor is not None:
            anchor,initial,pan,circular=self._zoom_anchor
            base=QPointF(self.width()/2,self.height()/2) if circular else QPointF(60,self.height()/2)
            delta=anchor-base;ratio=zoom/initial
            self._pan=QPointF(delta.x()-(delta.x()-pan.x())*ratio,
                             delta.y()-(delta.y()-pan.y())*ratio if circular else pan.y())
        self._zoom=zoom;self.update()

    def _finish_zoom(self):
        self._set_animated_zoom(self._zoom_target);self._zoom_anchor=None

    def _on_motion_changed(self):
        from ui import motion
        self._zoom_animation.stop();self._zoom_animation.setDuration(motion.duration('map_zoom'))
        self._set_animated_zoom(self._zoom_target);self._zoom_anchor=None
        if motion.reduced():self._end_flash()
        self.update()

    def reset_view(self):
        self._zoom_animation.stop();self._zoom_anchor=None;self._end_flash()
        self._zoom = 1.0
        self._zoom_target = 1.0
        self._pan = QPointF(0, 0)
        self._rotation = 0.0
        self.update()

    @property
    def is_circular_view(self) -> bool:
        if not self.sequence:
            return True
        if self._view_mode == "circular":
            return True
        if self._view_mode == "linear":
            return False
        return self.sequence.is_circular

    # ------------------------------------------------------------------ #
    # Paint
    # ------------------------------------------------------------------ #
    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.setRenderHint(QPainter.TextAntialiasing)
        p.fillRect(self.rect(), QColor(theme.c("map_bg")))
        self._label_rects = []
        self._primer_label_hits=[]
        self._enzyme_label_hits=[]
        self._enzyme_marker_hits=[]
        self._placed_label_rects=[]
        self._hidden_label_count=0
        self._details_rect=QRectF()
        self._linear_label_rects=[]

        if not self.sequence or len(self.sequence) == 0:
            p.setPen(QColor(theme.c("text_dim")))
            p.setFont(theme.ui_font(13))
            p.drawText(self.rect(), Qt.AlignCenter, "Open a file to view the map")
            return

        if self.is_circular_view:
            self._draw_circular(p)
        else:
            self._draw_linear(p)
        if self._hidden_label_count:
            text=f'{self._hidden_label_count:,} labels hidden · Details…'
            p.setFont(theme.ui_font(8));fm=QFontMetrics(p.font())
            width=min(self.width()-16,fm.horizontalAdvance(text)+12)
            self._details_rect=QRectF(self.width()-width-8,self.height()-26,width,22)
            p.fillRect(self._details_rect,QColor(theme.c('map_bg')))
            p.setPen(QColor(theme.c('accent')));p.drawText(self._details_rect,Qt.AlignCenter,text)

    # ================================================================== #
    #  Circular map
    # ================================================================== #
    def _geometry(self):
        w, h = self.width(), self.height()
        cx = w / 2 + self._pan.x()
        cy = h / 2 + self._pan.y()
        radius = min(w, h) * 0.30
        if self._show_enzymes and self._enzyme_sites:
            # Leave readable columns beside the unzoomed ring. Zoom/pan may
            # overflow the viewport, but labels must never be pushed onto DNA.
            gutter=min(220,w*0.23)
            radius=min(radius,max(24,(w-2*gutter-32)/2-26))
        base_r = radius * self._zoom
        return cx, cy, base_r

    def _bp_to_angle(self, bp: float, seq_len: int) -> float:
        """Degrees (Qt convention: 0 = 3 o'clock, CCW positive). 0 bp = 12 o'clock, clockwise."""
        return 90 - (bp / seq_len * 360) + self._rotation

    def _polar(self, cx, cy, r, angle_deg):
        a = math.radians(angle_deg)
        return QPointF(cx + r * math.cos(a), cy - r * math.sin(a))

    def _draw_circular(self, p: QPainter):
        cx, cy, base_r = self._geometry()
        seq_len = len(self.sequence)
        track_w = max(10, 16 * self._zoom)
        outer_r = base_r + 4 * self._zoom
        inner_r = base_r - 4 * self._zoom - track_w
        self._pending_labels = []

        # Selection arc (behind everything)
        for s,e in self._selection_parts or ([self._selection] if self._selection else []):
            a0 = self._bp_to_angle(s, seq_len)
            span = -((e - s) / seq_len * 360)
            rr = outer_r + track_w + 2
            rect = QRectF(cx - rr, cy - rr, 2 * rr, 2 * rr)
            p.setPen(QPen(QColor(theme.c("accent")), 3))
            p.drawArc(rect, int(a0 * 16), int(span * 16))
            path = QPainterPath()
            r_in = inner_r - 2
            path.arcMoveTo(rect, a0)
            path.arcTo(rect, a0, span)
            rect_in = QRectF(cx - r_in, cy - r_in, 2 * r_in, 2 * r_in)
            path.arcTo(rect_in, a0 + span, -span)
            path.closeSubpath()
            col = QColor(theme.c("accent"))
            col.setAlpha(28)
            p.fillPath(path, col)

        # Backbone ring
        p.setPen(QPen(QColor(theme.c("backbone")), max(2, 2.5 * self._zoom)))
        p.setBrush(Qt.NoBrush)
        p.drawEllipse(QPointF(cx, cy), base_r, base_r)
        for region in self._color_regions():
            radius=base_r+region.get("strand",0)*3*self._zoom
            rect=QRectF(cx-radius,cy-radius,2*radius,2*radius)
            a0=90+self._rotation-region["start"]/seq_len*360
            span=-(region["end"]-region["start"])/seq_len*360
            p.setPen(QPen(QColor(region["color"]),max(3,3*self._zoom)))
            p.drawArc(rect,int(a0*16),int(span*16))

        self._draw_circular_ticks(p, cx, cy, base_r, seq_len, inner_r - 6 * self._zoom)

        # Features
        if self._show_features:
            from ui.map_feature_geometry import map_features
            feats = sorted([f for f in map_features(self.sequence,circular=True) if f.visible],
                           key=lambda f: -((f.end-f.start)%seq_len or seq_len))
            for feat in feats:
                r = outer_r if feat.strand == 1 else inner_r
                self._draw_feature_arc(p, feat, cx, cy, r, track_w, seq_len)

        # Primers
        if self._show_primers:
            primer_r = outer_r + track_w + 8 * self._zoom
            for pr in self._effective_primers():
                if pr.visible and pr.is_bound:
                    self._draw_primer_arc(p, pr, cx, cy, primer_r, seq_len)

        # Enzymes
        if self._show_enzymes and self._enzyme_sites:
            self._draw_circular_enzymes(p, cx, cy, base_r, outer_r + track_w, seq_len)

        # Outer labels (features that don't fit + enzymes), stacked to avoid overlaps
        label_r = outer_r + track_w + 34 * self._zoom
        if self._show_primers and any(pr.is_bound for pr in self._effective_primers()):
            label_r += 12 * self._zoom
        self._layout_radial_labels(p, cx, cy, label_r)

        # Flash dot
        if self._flash_pos is not None:
            pt = self._polar(cx, cy, base_r, self._bp_to_angle(self._flash_pos, seq_len))
            color=QColor(theme.c("accent"));color.setAlphaF(self._flash_alpha)
            edge=QColor(theme.c("map_bg"));edge.setAlphaF(self._flash_alpha)
            p.setBrush(QBrush(color));p.setPen(QPen(edge,2))
            p.drawEllipse(pt, 6, 6)

        # Centre label
        p.setPen(QColor(theme.c("text")))
        name_font = theme.ui_font(max(9, int(13 * min(self._zoom, 1.6))), bold=True)
        p.setFont(name_font)
        fm = QFontMetrics(name_font)
        name_text = fm.elidedText(self.sequence.name, Qt.ElideRight, int(base_r * 1.5))
        p.drawText(QRectF(cx - base_r * 0.8, cy - 16, base_r * 1.6, 24), Qt.AlignCenter, name_text)
        p.setFont(theme.ui_font(max(7, int(10 * min(self._zoom, 1.6)))))
        p.setPen(QColor(theme.c("text_dim")))
        p.drawText(QRectF(cx - 80, cy + 8, 160, 18), Qt.AlignCenter, f"{seq_len:,} bp")

    def _draw_circular_ticks(self, p, cx, cy, base_r, seq_len, label_r=None):
        p.setFont(theme.ui_font(max(6, int(7.5 * min(self._zoom, 1.5)))))
        interval = self._nice_interval(seq_len)
        if label_r is None:
            label_r = base_r - 14 * self._zoom - 4
        title_metrics=QFontMetrics(theme.ui_font(max(9,int(13*min(self._zoom,1.6))),bold=True))
        title=title_metrics.elidedText(self.sequence.name,Qt.ElideRight,int(base_r*1.5))
        size_metrics=QFontMetrics(theme.ui_font(max(7,int(10*min(self._zoom,1.6)))))
        reserved_width=max(title_metrics.horizontalAdvance(title),size_metrics.horizontalAdvance(f'{seq_len:,} bp'))+8
        self._center_label_rect=QRectF(cx-reserved_width/2,cy-18,reserved_width,48)
        self._circular_tick_label_boxes=[]
        for pos in range(0, seq_len, interval):
            ang = self._bp_to_angle(pos, seq_len)
            p.setPen(QPen(QColor(theme.c("tick")), 1))
            p.drawLine(self._polar(cx, cy, base_r - 4, ang), self._polar(cx, cy, base_r + 4, ang))
            lbl = f"{pos // 1000}k" if pos >= 1000 and pos % 1000 == 0 else \
                (f"{pos / 1000:g}k" if pos >= 1000 else str(pos))
            lp = self._polar(cx, cy, label_r, ang)
            p.setPen(QColor(theme.c("text_dim")))
            fm = QFontMetrics(p.font())
            x=lp.x()-fm.horizontalAdvance(lbl)/2;y=lp.y()+fm.ascent()/2-1
            box=QRectF(x-2,y-fm.ascent()-2,fm.horizontalAdvance(lbl)+4,fm.height()+4)
            if box.intersects(self._center_label_rect) or any(box.intersects(previous) for previous in self._circular_tick_label_boxes):continue
            self._circular_tick_label_boxes.append(box);p.drawText(QPointF(x,y),lbl)

    def _feature_path(self, cx, cy, r, track_w, start_angle, span) -> QPainterPath:
        outer = r + track_w
        inner = r
        rect_outer = QRectF(cx - outer, cy - outer, 2 * outer, 2 * outer)
        rect_inner = QRectF(cx - inner, cy - inner, 2 * inner, 2 * inner)
        path = QPainterPath()
        mid_r = (outer + inner) / 2
        arrow_span = min(abs(span) * 0.25, 360 * 6 / (2 * math.pi * mid_r))  # ~6px tip
        if abs(span) > 1.5 and arrow_span > 0:
            body_span = span + (arrow_span if span < 0 else -arrow_span)
            path.arcMoveTo(rect_outer, start_angle)
            path.arcTo(rect_outer, start_angle, body_span)
            tip = self._polar(cx, cy, mid_r, start_angle + span)
            path.lineTo(tip)
            path.arcTo(rect_inner, start_angle + body_span, 0)
            path.arcTo(rect_inner, start_angle + body_span, -body_span)
        else:
            path.arcMoveTo(rect_outer, start_angle)
            path.arcTo(rect_outer, start_angle, span)
            path.arcTo(rect_inner, start_angle + span, -span)
        path.closeSubpath()
        return path

    def _draw_feature_arc(self, p, feat: Feature, cx, cy, r, track_w, seq_len):
        from ui.map_feature_geometry import original_feature
        color = QColor(feat.color or theme.c("text_dim"))
        is_hovered = original_feature(feat) is self._hovered_feature
        is_selected = original_feature(feat) is self._selected_feature
        if is_hovered:
            color = color.lighter(118)

        length = (feat.end - feat.start) % seq_len or seq_len
        start_angle = self._bp_to_angle(feat.start, seq_len)
        span = -(length / seq_len * 360)
        if feat.strand == -1:
            # arrow points backwards: draw from end
            start_angle = self._bp_to_angle(feat.end, seq_len)
            span = -span
        path = self._feature_path(cx, cy, r, track_w, start_angle, span)

        p.setPen(QPen(QColor(theme.c("map_bg")), 0.8))
        p.setBrush(QBrush(color))
        p.drawPath(path)
        if is_selected:
            p.setPen(QPen(QColor(theme.c("accent")), 2.2))
            p.setBrush(Qt.NoBrush)
            p.drawPath(path)

        if not self._show_labels:
            return
        # Label
        label = feat.label
        mid_bp = feat.start + length / 2
        mid_angle = self._bp_to_angle(mid_bp, seq_len)
        label_r = r + track_w / 2
        arc_len_px = abs(span) / 360 * 2 * math.pi * label_r
        font = theme.ui_font(max(7, int(8.5 * min(self._zoom, 1.5))))
        p.setFont(font)
        fm = QFontMetrics(font)
        tw = fm.horizontalAdvance(label)
        if arc_len_px > tw + 8 and track_w >= fm.height() - 2:
            lp = self._polar(cx, cy, label_r, mid_angle)
            lum = 0.299 * color.red() + 0.587 * color.green() + 0.114 * color.blue()
            p.setPen(QColor("#000000") if lum > 150 else QColor("#ffffff"))
            p.save()
            p.translate(lp)
            # text baseline follows the tangent; keep the text upright
            phi = (90 - mid_angle) % 360
            if 90 < phi < 270:
                phi += 180
            p.rotate(phi)
            p.drawText(QPointF(-tw / 2, fm.height() / 3), label)
            p.restore()
        elif arc_len_px > 3:
            # Label outside with a leader line (name not truncated; tooltip covers hover)
            if fm.horizontalAdvance(label) > 160:
                label = fm.elidedText(label, Qt.ElideRight, 160)
            self._pending_labels.append({
                "angle": mid_angle, "text": label, "font": font,
                "dot": None, "start": self._polar(cx, cy, r + track_w + 2, mid_angle),
                "color": QColor(theme.c("text")), "feature": feat,
            })

    def _draw_primer_arc(self, p, pr, cx, cy, r, seq_len):
        from ui.primer_colors import primer_color
        col = QColor(primer_color(pr))
        a0 = self._bp_to_angle(pr.start, seq_len)
        span = -((pr.end - pr.start) / seq_len * 360)
        span = min(span, -1.2) if span > -1.2 else span   # keep visible
        rect = QRectF(cx - r, cy - r, 2 * r, 2 * r)
        p.setPen(QPen(col, max(2, 2.5 * self._zoom), Qt.SolidLine, Qt.RoundCap))
        p.drawArc(rect, int(a0 * 16), int(span * 16))
        # arrow head
        tip_ang = a0 + span if pr.strand == 1 else a0
        tip = self._polar(cx, cy, r, tip_ang)
        direction = -1 if pr.strand == 1 else 1
        back = self._polar(cx, cy, r, tip_ang - direction * 2.5)
        vx, vy = tip.x() - back.x(), tip.y() - back.y()
        nrm = math.hypot(vx, vy) or 1
        vx, vy = vx / nrm * 6, vy / nrm * 6
        path = QPainterPath()
        path.moveTo(tip)
        path.lineTo(QPointF(tip.x() - vx - vy * 0.6, tip.y() - vy + vx * 0.6))
        path.lineTo(QPointF(tip.x() - vx + vy * 0.6, tip.y() - vy - vx * 0.6))
        path.closeSubpath()
        p.fillPath(path, col)
        # label (joins the collision-free outer label stack)
        mid = self._bp_to_angle((pr.start + pr.end) / 2, seq_len)
        self._pending_labels.append({
            "angle": mid, "text": pr.name, "font": theme.ui_font(7),
            "dot": None, "start": self._polar(cx, cy, r + 3, mid),
            "color": col, "feature": None, "primer": pr,
        })

    def _draw_circular_enzymes(self, p, cx, cy, base_r, feature_outer_r, seq_len):
        font = theme.ui_font(max(7, int(8 * min(self._zoom, 1.5))))
        col = QColor(theme.c("enzyme"))
        groups: dict[int, list[str]] = {}
        for s in self._enzyme_sites:
            groups.setdefault(s.cut_top, []).append(s.enzyme)
        for pos in sorted(groups):
            names = sorted(set(groups[pos]))
            text = ", ".join(names) + f" ({pos + 1:,})"
            ang = self._bp_to_angle(pos, seq_len)
            dot=self._polar(cx,cy,base_r,ang)
            self._enzyme_marker_hits.append((dot,pos,text))
            p.setBrush(QBrush(col));p.setPen(Qt.NoPen);p.drawEllipse(dot,2.6,2.6)
            self._pending_labels.append({
                "angle": ang, "text": text, "font": font,
                "dot": dot, "dot_drawn": True, "enzyme_position": pos,
                "start": self._polar(cx, cy, feature_outer_r + 2, ang),
                "color": col, "feature": None,
            })

    def _layout_radial_labels(self, p: QPainter, cx, cy, label_r):
        """Place all pending outer labels radially, stacking to avoid overlaps."""
        items = self._pending_labels
        if not items:
            return
        _,_,base_r=self._geometry()
        exclusion=base_r+4*self._zoom+max(10,16*self._zoom)+6
        if self._show_primers and any(pr.is_bound for pr in self._effective_primers()):
            exclusion+=12*self._zoom
        for it in items:
            fm = QFontMetrics(it["font"])
            tw = fm.horizontalAdvance(it["text"])
            th = fm.height()
            elbow = self._polar(cx, cy, label_r, it["angle"])
            right = math.cos(math.radians(it["angle"])) >= 0
            x = elbow.x() + 4 if right else elbow.x() - 4 - tw
            it["rect"] = QRectF(x, elbow.y() - th / 2, tw, th)
            it["right"] = right
            it["full_text"]=it["text"]
        from ui.label_layout import stack_labels,elide_label
        visible, hidden = [], []
        for side in (True, False):
            group = [item for item in items if item["right"] == side]
            # Columns remain outside the complete ring, including feature and
            # primer tracks. Insufficient space hides a label, never its cut.
            candidates=[]
            for item in group:
                rect = item["rect"]
                edge=max(8,cx+exclusion+12) if side else min(self.width()-8,cx-exclusion-12)
                max_width=min(220,self.width()-8-edge if side else edge-8)
                if max_width<30:
                    hidden.append(item);continue
                if rect.width() > max_width:
                    suffix=f' ({item["enzyme_position"]+1:,})' if 'enzyme_position' in item else ''
                    item["text"] = elide_label(item["text"],QFontMetrics(item["font"]),max_width,suffix)
                    rect.setWidth(QFontMetrics(item["font"]).horizontalAdvance(item["text"]))
                if side:
                    rect.moveLeft(edge)
                else:
                    rect.moveRight(edge)
                candidates.append(item)
            kept, omitted = stack_labels(candidates, 8, self.height()-30, gap=4)
            visible.extend(kept); hidden.extend(omitted)
        self._placed_label_rects = [QRectF(item["rect"]) for item in visible]
        self._hidden_label_count = len(hidden)
        items = visible
        for it in items:
            rect = it["rect"]
            anchor = QPointF(rect.left() - 3 if it["right"] else rect.right() + 3, rect.center().y())
            p.setPen(QPen(QColor(theme.c("tick")), 0.8))
            if it["dot"] is not None:
                p.setBrush(QBrush(it["color"]))
                p.setPen(Qt.NoPen)
                if not it.get('dot_drawn'):p.drawEllipse(it["dot"], 2.6, 2.6)
                p.setPen(QPen(QColor(theme.c("tick")), 0.8))
                p.drawLine(it["dot"], it["start"])
            p.drawLine(it["start"], anchor)
            p.setFont(it["font"])
            p.setPen(it["color"])
            p.drawText(rect, Qt.AlignVCenter | Qt.AlignLeft, it["text"])
            if 'enzyme_position' in it:
                self._enzyme_label_hits.append((QRectF(rect),it['enzyme_position'],it['full_text']))
            if 'primer' in it:self._primer_label_hits.append((QRectF(rect),it['primer']))
            if it["feature"] is not None:
                self._label_rects.append((QRectF(rect), it["feature"]))
        self._pending_labels = []

    def _nice_interval(self, seq_len: int) -> int:
        for step in [10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000]:
            if seq_len / step <= 16:
                return step
        return max(1, seq_len // 10)

    # ================================================================== #
    #  Linear map
    # ================================================================== #
    def _linear_geometry(self):
        w, h = self.width(), self.height()
        margin = 60
        seq_len = len(self.sequence)
        usable = (w - 2 * margin) * self._zoom
        x0 = margin + self._pan.x()

        def bp_to_x(pos):
            return x0 + (pos / seq_len) * usable

        def x_to_bp(x):
            return int((x - x0) / usable * seq_len)

        backbone_y = h * 0.5 + self._pan.y()
        return bp_to_x, x_to_bp, backbone_y

    def _draw_linear(self, p: QPainter):
        w, h = self.width(), self.height()
        seq_len = len(self.sequence)
        bp_to_x, _, backbone_y = self._linear_geometry()
        track_h = max(12, int(16 * self._zoom))

        # selection
        for s,e in self._selection_parts or ([self._selection] if self._selection else []):
            col = QColor(theme.c("accent"))
            col.setAlpha(40)
            p.fillRect(QRectF(bp_to_x(s), backbone_y - 90, bp_to_x(e) - bp_to_x(s), 180), col)

        # backbone
        p.setPen(QPen(QColor(theme.c("backbone")), 3))
        p.drawLine(QPointF(bp_to_x(0), backbone_y), QPointF(bp_to_x(seq_len), backbone_y))
        for region in self._color_regions():
            y=backbone_y-region.get("strand",0)*3
            p.setPen(QPen(QColor(region["color"]),3))
            p.drawLine(QPointF(bp_to_x(region["start"]),y),QPointF(bp_to_x(region["end"]),y))
        p.setPen(QPen(QColor(theme.c("backbone")),1))
        for pos in (0, seq_len):
            x = bp_to_x(pos)
            p.drawLine(QPointF(x, backbone_y - 6), QPointF(x, backbone_y + 6))

        # features
        if self._show_features:
            self._draw_linear_features(p, bp_to_x, backbone_y, track_h)

        # primers
        if self._show_primers:
            font = theme.ui_font(7)
            p.setFont(font)
            fm = QFontMetrics(font)
            for pr in self._effective_primers():
                if not (pr.visible and pr.is_bound):
                    continue
                from ui.primer_colors import primer_color
                col = QColor(primer_color(pr))
                x1, x2 = bp_to_x(pr.start), bp_to_x(pr.end)
                if x2 - x1 < 6:
                    x2 = x1 + 6
                y = backbone_y - 14 if pr.strand == 1 else backbone_y + 14
                p.setPen(QPen(col, 2))
                p.drawLine(QPointF(x1, y), QPointF(x2, y))
                tri = QPainterPath()
                if pr.strand == 1:
                    tri.moveTo(x2, y); tri.lineTo(x2 - 5, y - 3); tri.lineTo(x2 - 5, y + 3)
                else:
                    tri.moveTo(x1, y); tri.lineTo(x1 + 5, y - 3); tri.lineTo(x1 + 5, y + 3)
                tri.closeSubpath()
                p.fillPath(tri, col)
                p.setPen(col)
                p.drawText(QPointF(x1, y - 4 if pr.strand == 1 else y + fm.ascent() + 3), pr.name)
                label_y=y-4-fm.ascent() if pr.strand==1 else y+3
                self._primer_label_hits.append((QRectF(x1,label_y,fm.horizontalAdvance(pr.name),fm.height()),pr))
                self._primer_label_hits.append((QRectF(x1,y-4,max(6,x2-x1),8),pr))

        # enzymes
        if self._show_enzymes and self._enzyme_sites:
            font = theme.ui_font(max(7, int(8 * min(self._zoom, 1.5))))
            p.setFont(font)
            fm = QFontMetrics(font)
            col = QColor(theme.c("enzyme"))
            groups: dict[int, list[str]] = {}
            for s in self._enzyme_sites:
                groups.setdefault(s.cut_top, []).append(s.enzyme)
            top_y = backbone_y - 60 - 40 * self._zoom
            row_intervals = []
            self._linear_label_rects = []
            omitted = 0
            max_rows = max(1, int((top_y-12)/(fm.height()+5)))
            for pos in sorted(groups):
                x = bp_to_x(pos)
                text = ", ".join(sorted(set(groups[pos]))) + f" ({pos+1:,})"
                full_text=text
                dot=QPointF(x,backbone_y)
                self._enzyme_marker_hits.append((dot,pos,full_text))
                p.setBrush(QBrush(col));p.setPen(Qt.NoPen);p.drawEllipse(dot,2.6,2.6)
                from ui.label_layout import elide_label
                text = elide_label(text,fm,min(240,self.width()-20),f' ({pos+1:,})')
                width = fm.horizontalAdvance(text)
                left = max(8,min(x-width/2,self.width()-width-8))
                row = next((i for i, intervals in enumerate(row_intervals)
                            if all(left+width+6<=a or left>=b+6 for a,b in intervals)),len(row_intervals))
                if row >= max_rows:
                    omitted += 1
                    continue
                if row == len(row_intervals):row_intervals.append([])
                row_intervals[row].append((left,left+width))
                y = max(8,top_y-row*(fm.height()+5))
                rect = QRectF(left,y,width,fm.height())
                self._linear_label_rects.append(rect)
                self._enzyme_label_hits.append((QRectF(rect),pos,full_text))
                p.setPen(QPen(QColor(theme.c("tick")),0.8))
                p.drawLine(QPointF(x,backbone_y-4),QPointF(rect.center().x(),rect.bottom()+2))
                p.setBrush(QBrush(col));p.setPen(Qt.NoPen);p.drawEllipse(QPointF(x,backbone_y),2.6,2.6)
                p.setPen(col);p.drawText(rect,Qt.AlignLeft|Qt.AlignVCenter,text)
            self._hidden_label_count=omitted

        # flash
        if self._flash_pos is not None:
            color=QColor(theme.c("accent"));color.setAlphaF(self._flash_alpha)
            edge=QColor(theme.c("map_bg"));edge.setAlphaF(self._flash_alpha)
            p.setBrush(QBrush(color));p.setPen(QPen(edge,2))
            p.drawEllipse(QPointF(bp_to_x(self._flash_pos), backbone_y), 6, 6)

        # ruler
        self._draw_linear_ruler(p, bp_to_x, seq_len, backbone_y + 70 + 30 * self._zoom)

        # name
        p.setPen(QColor(theme.c("text")))
        p.setFont(theme.ui_font(12, bold=True))
        topo = "circular" if self.sequence.is_circular else "linear"
        p.drawText(QPointF(16, 24), f"{self.sequence.name}  ({seq_len:,} bp, {topo})")

    def _draw_linear_features(self, p, bp_to_x, backbone_y, track_h):
        fwd_rows: list[list[tuple[float, float]]] = [[]]
        rev_rows: list[list[tuple[float, float]]] = [[]]
        from ui.map_feature_geometry import map_features
        feats = sorted([f for f in map_features(self.sequence,circular=False) if f.visible], key=lambda f: f.start)
        font = theme.ui_font(max(7, int(8.5 * min(self._zoom, 1.5))))
        p.setFont(font)
        fm = QFontMetrics(font)
        for feat in feats:
            fx = bp_to_x(feat.start)
            fw = max(2.0, bp_to_x(feat.end) - fx)
            rows = fwd_rows if feat.strand == 1 else rev_rows
            row = None
            for r_idx, occ in enumerate(rows):
                if not any(fx < ox + ow + 4 and fx + fw > ox - 4 for ox, ow in occ):
                    row = r_idx
                    break
            if row is None:
                rows.append([])
                row = len(rows) - 1
            rows[row].append((fx, fw))
            gap = 4
            if feat.strand == 1:
                fy = backbone_y - 26 - (row + 1) * (track_h + gap)
            else:
                fy = backbone_y + 26 + row * (track_h + gap)

            color = QColor(feat.color or theme.c("text_dim"))
            from ui.map_feature_geometry import original_feature
            if original_feature(feat) is self._hovered_feature:
                color = color.lighter(118)
            arrow_w = min(track_h * 0.5, fw * 0.3)
            path = QPainterPath()
            if feat.strand == 1:
                path.moveTo(fx, fy)
                path.lineTo(fx + fw - arrow_w, fy)
                path.lineTo(fx + fw, fy + track_h / 2)
                path.lineTo(fx + fw - arrow_w, fy + track_h)
                path.lineTo(fx, fy + track_h)
            else:
                path.moveTo(fx + fw, fy)
                path.lineTo(fx + arrow_w, fy)
                path.lineTo(fx, fy + track_h / 2)
                path.lineTo(fx + arrow_w, fy + track_h)
                path.lineTo(fx + fw, fy + track_h)
            path.closeSubpath()
            p.setBrush(QBrush(color))
            p.setPen(QPen(QColor(theme.c("accent")), 2) if original_feature(feat) is self._selected_feature
                     else QPen(QColor(theme.c("map_bg")), 0.8))
            p.drawPath(path)
            self._label_rects.append((QRectF(fx, fy, fw, track_h), feat))

            if not self._show_labels:
                continue
            lbl = feat.label
            tw = fm.horizontalAdvance(lbl)
            if fw > tw + 8:
                lum = 0.299 * color.red() + 0.587 * color.green() + 0.114 * color.blue()
                p.setPen(QColor("#000000") if lum > 150 else QColor("#ffffff"))
                p.drawText(QRectF(fx + 2, fy, fw - 4, track_h), Qt.AlignCenter, lbl)
            elif fw > 6:
                p.setPen(QColor(theme.c("text")))
                lbl = fm.elidedText(lbl, Qt.ElideRight, 140)
                y = fy - 3 if feat.strand == 1 else fy + track_h + fm.ascent() + 1
                p.drawText(QPointF(fx, y), lbl)

    def _draw_linear_ruler(self, p, bp_to_x, seq_len, ruler_y):
        p.setFont(theme.ui_font(7))
        fm = QFontMetrics(p.font())
        interval = self._nice_interval(seq_len)
        p.setPen(QPen(QColor(theme.c("tick")), 1))
        p.drawLine(QPointF(bp_to_x(0), ruler_y), QPointF(bp_to_x(seq_len), ruler_y))
        for pos in range(0, seq_len + 1, interval):
            x = bp_to_x(pos)
            p.setPen(QPen(QColor(theme.c("tick")), 1))
            p.drawLine(QPointF(x, ruler_y - 4), QPointF(x, ruler_y + 4))
            lbl = f"{pos / 1000:g}k" if pos >= 1000 else str(pos)
            p.setPen(QColor(theme.c("text_dim")))
            p.drawText(QPointF(x - fm.horizontalAdvance(lbl) / 2, ruler_y + 16), lbl)

    # ================================================================== #
    #  Hit testing / mouse
    # ================================================================== #
    def _bp_at(self, pos: QPointF) -> int | None:
        if not self.sequence:
            return None
        seq_len = len(self.sequence)
        if self.is_circular_view:
            cx, cy, base_r = self._geometry()
            dx, dy = pos.x() - cx, cy - pos.y()
            ang = math.degrees(math.atan2(dy, dx))
            seq_angle = (90 - ang + self._rotation) % 360
            return int(seq_angle / 360 * seq_len) % seq_len
        _, x_to_bp, _ = self._linear_geometry()
        bp = x_to_bp(pos.x())
        return bp if 0 <= bp < seq_len else None

    def _feature_at(self, pos: QPointF) -> Feature | None:
        if not self._show_features or not self.sequence or len(self.sequence) == 0:
            return None
        # outer labels first
        for rect, feat in self._label_rects:
            if rect.contains(pos):
                return self._owned_feature(feat)
        seq_len = len(self.sequence)
        if self.is_circular_view:
            cx, cy, base_r = self._geometry()
            r = math.hypot(pos.x() - cx, cy - pos.y())
            track_w = max(10, 16 * self._zoom)
            outer = base_r + 4 * self._zoom + track_w
            inner = base_r - 4 * self._zoom - track_w
            if r < inner - 2 or r > outer + 2:
                return None
            strand = 1 if r >= base_r else -1
            bp = self._bp_at(pos)
            from ui.map_feature_geometry import map_features
            segments=map_features(self.sequence,circular=False)
            cands = [f for f in segments
                     if f.visible and f.strand == strand and f.start <= bp < f.end]
            if not cands:
                cands = [f for f in segments if f.visible and f.start <= bp < f.end]
            if cands:
                return self._owned_feature(min(cands, key=lambda f: f.end - f.start))
            return None
        bp = self._bp_at(pos)
        if bp is None:
            return None
        from ui.map_feature_geometry import map_features
        cands = [f for f in map_features(self.sequence,circular=False) if f.visible and f.start <= bp < f.end]
        return self._owned_feature(min(cands, key=lambda f: f.end - f.start)) if cands else None

    def _feature_tooltip(self,feature):
        from html import escape
        parts=feature.parts or ([[feature.start,len(self.sequence)],[0,feature.end]] if self.sequence.is_circular and feature.start>feature.end else [[feature.start,feature.end]])
        parts=[(a,b) for a,b in parts if b>a];length=sum(b-a for a,b in parts)
        region='; '.join(f'{a+1:,}–{b:,}' for a,b in parts[:8])
        if len(parts)>8:region+=f'; … ({len(parts):,} parts)'
        notes=str(feature.notes);notes=notes[:1200]+('…' if len(notes)>1200 else '')
        return ('<qt><b>'+escape(str(feature.label))+'</b><br>Type: '+escape(str(feature.type))+
                f'<br>{"Regions" if len(parts)>1 else "Position"}: {region} ({length:,} bp)<br>'+
                'Strand: '+({1:'Forward (+)',-1:'Reverse (−)'}.get(feature.strand,'Unspecified'))+
                ('<br>'+escape(notes).replace('\n','<br>') if notes else '')+'</qt>')

    def _on_backbone(self, pos: QPointF) -> bool:
        if not self.sequence or not self.is_circular_view:
            return False
        cx, cy, base_r = self._geometry()
        r = math.hypot(pos.x() - cx, cy - pos.y())
        return abs(r - base_r) < 6

    def mouseMoveEvent(self, event: QMouseEvent):
        if self._drag_start is None and self._details_rect.contains(event.position()):
            self.setCursor(Qt.PointingHandCursor)
            QToolTip.showText(event.globalPosition().toPoint(),'Review all enabled map annotations, including labels that do not fit.',self)
            return
        self.setCursor(Qt.ArrowCursor)
        if self._drag_start is not None and self._selection_gesture is not None and event.buttons() & self._selection_gesture['button']:
            if not self._gesture_current():self._drag_start=None;self._selection_gesture=None;self._drag_moved=False;return
            delta = event.position() - self._drag_start
            if (event.position()-self._selection_gesture['origin']).manhattanLength() > 3:
                self._drag_moved = True
            if self._selection_gesture['kind']=='select':
                if self._drag_moved:self._update_map_selection(event.position())
                return
            if not self._drag_moved:return
            self._pan += delta
            self._drag_start = event.position()
            self.update()
            return
        enzyme=self._enzyme_at(event.position())
        if enzyme is not None:
            from html import escape
            if self._hovered_feature is not None:self._hovered_feature=None;self.update()
            QToolTip.showText(event.globalPosition().toPoint(),'<qt>'+escape(enzyme[1])+'</qt>',self)
            return
        feat = self._feature_at(event.position())
        if feat is not self._hovered_feature:
            self._hovered_feature = feat
            self.update()
        if feat:
            QToolTip.showText(
                event.globalPosition().toPoint(),
                self._feature_tooltip(feat),
                self)
        else:
            bp = self._bp_at(event.position())
            if bp is not None and (self._on_backbone(event.position()) or not self.is_circular_view):
                QToolTip.showText(event.globalPosition().toPoint(), f"{bp + 1:,} bp", self)
            else:
                QToolTip.hideText()

    def mousePressEvent(self, event: QMouseEvent):
        if event.button() not in (Qt.LeftButton,Qt.MiddleButton):
            return
        self._details_press=event.button()==Qt.LeftButton and self._details_rect.contains(event.position())
        if self._details_press:self._selection_gesture=None;self._drag_start=None;return
        self._zoom_animation.stop();self._zoom_target=self._zoom;self._zoom_anchor=None
        self._drag_start = event.position()
        self._drag_moved = False
        source=self.sequence;point=event.position();feature=self._feature_at(point)
        selectable=self._selection_surface(point,feature)
        pan=event.button()==Qt.MiddleButton or bool(event.modifiers() & Qt.AltModifier)
        base=self._selection_base(point)
        self._selection_gesture=dict(kind='select' if selectable and not pan else 'pan',button=event.button(),source=source,
            dna=source.seq if source is not None else None,topology=source.topology if source is not None else None,start=base,previous=base,travel=0,origin=QPointF(point))

    def mouseReleaseEvent(self, event: QMouseEvent):
        if event.button() not in (Qt.LeftButton,Qt.MiddleButton):
            return
        if self._details_press:
            self._details_press=False
            if self._details_rect.contains(event.position()):self.show_map_details()
            return
        gesture=self._selection_gesture
        if gesture is None or gesture['button']!=event.button():return
        if not self._gesture_current():self._selection_gesture=None;self._drag_start=None;self._drag_moved=False;return
        if self._drag_moved and gesture['kind']=='select':
            parts=self._update_map_selection(event.position())
            self._selection_gesture=None;self._drag_start=None;self._drag_moved=False;self._range_anchor_parts=list(parts)
            if parts:self.region_selected.emit(parts[0][0],parts[-1][1])
            return
        if event.button()==Qt.MiddleButton:
            self._selection_gesture=None;self._drag_start=None;self._drag_moved=False;return
        if not self._drag_moved:
            if self.preparation_picking and event.button()==Qt.LeftButton:
                primer=next((pr for rect,pr in self._primer_label_hits if rect.contains(event.position())),None)
                if primer is not None:
                    self._selection_gesture=None;self._drag_start=None;self.primer_pick_requested.emit(getattr(primer,'_original',primer));return
            enzyme=self._enzyme_at(event.position())
            if enzyme is not None:
                if self.preparation_picking:
                    self.enzyme_pick_requested.emit(enzyme[1].split(' (')[0],event.modifiers())
                self._selected_feature=None;self.feature_clicked.emit(None)
                self._selection_gesture=None
                self.position_clicked.emit(enzyme[0]);self._range_anchor_parts=[(enzyme[0],enzyme[0])];self._drag_start=None;self._drag_moved=False;self.update();return
            feat = self._feature_at(event.position())
            if feat is not None and event.modifiers() & Qt.ShiftModifier and self._range_anchor_parts:
                from ui.sequence_selection import feature_ranges
                from ui.map_selection import spanning_ranges
                parts=spanning_ranges(self._range_anchor_parts+feature_ranges(getattr(feat,'_original',feat),len(self.sequence)),len(self.sequence),self.sequence.is_circular and self.is_circular_view)
                self._selection_gesture=None;self._selected_feature=None;self.feature_clicked.emit(None)
                self.set_selection_parts(parts);self.selection_changed.emit(parts)
                self._drag_start=None;self._drag_moved=False
                if parts:self.region_selected.emit(parts[0][0],parts[-1][1])
                return
            self._selected_feature = feat
            self.feature_clicked.emit(getattr(feat, "_original", feat))
            if feat is not None:
                from ui.sequence_selection import feature_ranges
                self._range_anchor_parts=feature_ranges(getattr(feat,'_original',feat),len(self.sequence))
            if feat is None:
                bp = self._bp_at(event.position())
                if bp is not None and self._selection_surface(event.position()):
                    self._selection_gesture=None
                    self.position_clicked.emit(bp)
                    self._range_anchor_parts=[(bp,bp)]
                else:self.set_selection(None);self.selection_changed.emit([]);self._range_anchor_parts=[]
            self.update()
        self._drag_start = None
        self._drag_moved = False
        self._selection_gesture=None

    def _gesture_current(self):
        gesture=self._selection_gesture;source=self.sequence
        return gesture is not None and source is gesture['source'] and (source is None or (source.seq,source.topology)==(gesture['dna'],gesture['topology']))

    def _selection_surface(self,point,feature=None):
        if self.sequence is None or not len(self.sequence):return False
        if self.is_circular_view:
            x,y,r=self._geometry();distance=math.hypot(point.x()-x,point.y()-y)
            return abs(distance-r)<8 or (feature is not None and abs(distance-r)<max(10,16*self._zoom)+10)
        _,_,y=self._linear_geometry()
        return abs(point.y()-y)<8 or feature is not None

    def _selection_base(self,point):
        if self.sequence is None or not len(self.sequence):return 0
        if self.is_circular_view:return self._bp_at(point) or 0
        _,to_bp,_=self._linear_geometry()
        return max(0,min(len(self.sequence),round(to_bp(point.x()))))

    def _update_map_selection(self,point):
        gesture=self._selection_gesture;n=len(self.sequence);base=self._selection_base(point)
        if self.is_circular_view and self.sequence.is_circular:
            delta=base-gesture['previous']
            if delta>n/2:delta-=n
            elif delta<-n/2:delta+=n
            gesture['travel']=max(-n,min(n,gesture['travel']+delta));gesture['previous']=base
            from ui.map_selection import circular_ranges
            parts=circular_ranges(gesture['start'],gesture['travel'],n)
        else:
            a,b=sorted((gesture['start'],base));parts=[(a,b)] if a<b else []
        self._selected_feature=None;self.set_selection_parts(parts);self.selection_changed.emit(parts);return parts

    def show_map_details(self):
        if self.sequence is None:return
        from ui.map_details import MapDetailsDialog,map_records
        from core.compatibility import content_fingerprint
        source=self.sequence;fingerprint=content_fingerprint(source)
        sites=tuple((site.enzyme,site.cut_top) for site in self._enzyme_sites)
        flags=(self._show_features,self._show_primers,self._show_enzymes)
        def current():
            return (self.sequence is source and content_fingerprint(source)==fingerprint
                and sites==tuple((site.enzyme,site.cut_top) for site in self._enzyme_sites)
                and flags==(self._show_features,self._show_primers,self._show_enzymes))
        dialog=MapDetailsDialog(map_records(self),source.name,len(source),current,self)
        def navigate(row):
            if not current():return
            if row.cut is not None:self.position_clicked.emit(row.cut);self.flash(row.cut)
            elif row.ranges:
                self.set_selection_parts(row.ranges);self.ranges_requested.emit(list(row.ranges));self.flash(row.ranges[0][0])
        dialog.navigate.connect(navigate)
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _enzyme_at(self,point):
        if not self.sequence or not self._show_enzymes:return None
        for rect,position,text in self._enzyme_label_hits:
            if rect.contains(point):return position,text
        nearest=min(self._enzyme_marker_hits,key=lambda item:(item[0].x()-point.x())**2+(item[0].y()-point.y())**2,default=None)
        if nearest is not None and math.hypot(nearest[0].x()-point.x(),nearest[0].y()-point.y())<=5:
            return nearest[1],nearest[2]
        return None

    def mouseDoubleClickEvent(self, event: QMouseEvent):
        feat = self._feature_at(event.position())
        if feat:
            self.feature_double_clicked.emit(getattr(feat, "_original", feat))

    def event(self,event):
        if event.type()==QEvent.ShortcutOverride:
            from ui.sequence_font_controls import font_key
            if font_key(event) in (-1,1):event.accept();return True
        return super().event(event)

    def keyPressEvent(self,event):
        from ui.sequence_font_controls import font_key
        change=font_key(event)
        if change in (-1,1):
            self.zoom(1.15 if change>0 else 1/1.15);event.accept();return
        super().keyPressEvent(event)

    def wheelEvent(self, event: QWheelEvent):
        delta=event.angleDelta().y()
        steps=delta/120 if delta else event.pixelDelta().y()/100
        if not steps:event.ignore();return
        self.zoom(math.exp(math.log(1.12)*max(-20,min(20,steps))),event.position())
        event.accept()


class MapWidget(QWidget):
    """MapCanvas + a small overlay toolbar (Display ▾, view mode, zoom, rotate)."""
    feature_clicked = Signal(object)
    feature_double_clicked = Signal(object)
    position_clicked = Signal(int)
    ranges_requested = Signal(object)
    selection_changed = Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        bar = QWidget()
        bar.setObjectName("mapToolbar")
        hl = QHBoxLayout(bar)
        hl.setContentsMargins(6, 3, 6, 3)
        hl.setSpacing(4)
        hl.addStretch()

        self._display_btn = QToolButton()
        self._display_btn.setText("Display ▾")
        self._display_btn.setPopupMode(QToolButton.InstantPopup)
        menu = QMenu(self._display_btn)
        self._act_feat = QAction("Features", menu, checkable=True, checked=True)
        self._act_enz = QAction("Enzymes", menu, checkable=True, checked=True)
        self._act_prim = QAction("Primers", menu, checkable=True, checked=True)
        self._act_lbl = QAction("Feature labels", menu, checkable=True, checked=True)
        for a in (self._act_feat, self._act_enz, self._act_prim, self._act_lbl):
            menu.addAction(a)
            a.toggled.connect(self._apply_display)
        self._display_btn.setMenu(menu)

        self._view_btn = QToolButton()
        self._view_btn.setText("View ▾")
        self._view_btn.setPopupMode(QToolButton.InstantPopup)
        vmenu = QMenu(self._view_btn)
        self._act_auto = QAction("Automatic (by topology)", vmenu, checkable=True, checked=True)
        self._act_circ = QAction("Circular", vmenu, checkable=True)
        self._act_lin = QAction("Linear", vmenu, checkable=True)
        for a, m in ((self._act_auto, "auto"), (self._act_circ, "circular"), (self._act_lin, "linear")):
            vmenu.addAction(a)
            a.triggered.connect(lambda _=False, mode=m: self._set_view_mode(mode))
        self._view_btn.setMenu(vmenu)

        from ui.view_icons import bind_button
        for kind, tip, cb in (("zoom_out", "Zoom out (Ctrl+-)", lambda: self.canvas.zoom(0.87)),
                              ("zoom_in", "Zoom in (Ctrl+=)", lambda: self.canvas.zoom(1.15)),
                              ("rotate_left", "Rotate counter-clockwise", lambda: self.canvas.rotate(-15)),
                              ("rotate_right", "Rotate clockwise", lambda: self.canvas.rotate(15)),
                              ("reset", "Reset view", lambda: self.canvas.reset_view())):
            b = QToolButton()
            b.setProperty('compactIcon',True)
            bind_button(b,kind);b.setToolButtonStyle(Qt.ToolButtonIconOnly)
            b.setAccessibleName(tip)
            b.setToolTip(tip)
            b.clicked.connect(cb)
            hl.addWidget(b)
        hl.addWidget(self._view_btn);hl.addWidget(self._display_btn)
        layout.addWidget(bar)

        self.canvas = MapCanvas()
        self.canvas.feature_clicked.connect(self.feature_clicked)
        self.canvas.feature_double_clicked.connect(self.feature_double_clicked)
        self.canvas.position_clicked.connect(self.position_clicked)
        self.canvas.ranges_requested.connect(self.ranges_requested)
        self.canvas.selection_changed.connect(self.selection_changed)
        vmenu.addSeparator();vmenu.addAction('Map Details…',self.canvas.show_map_details)
        layout.addWidget(self.canvas, stretch=1)
        theme.subscribe(self._apply_theme)
        self._apply_theme()

    def _apply_theme(self):
        self.findChild(QWidget, "mapToolbar").setStyleSheet(
            f"#mapToolbar {{ background: {theme.c('toolbar_bg')}; border-bottom: 1px solid {theme.c('border')}; }}")

    def _apply_display(self):
        self.canvas.set_display(features=self._act_feat.isChecked(),
                                enzymes=self._act_enz.isChecked(),
                                primers=self._act_prim.isChecked(),
                                labels=self._act_lbl.isChecked())

    def _set_view_mode(self, mode: str):
        self._act_auto.setChecked(mode == "auto")
        self._act_circ.setChecked(mode == "circular")
        self._act_lin.setChecked(mode == "linear")
        self.canvas.set_view_mode(mode)

    # Delegates ---------------------------------------------------------
    def set_sequence(self, seq):
        self.canvas.set_sequence(seq)

    def refresh(self):
        self.canvas.refresh()

    def set_enzyme_sites(self, sites):
        self.canvas.set_enzyme_sites(sites)

    def set_selection(self, start, end=None):
        self.canvas.set_selection(start, end)

    def select_feature(self, feat):
        self.canvas.select_feature(feat)

    def flash(self, pos: int):
        self.canvas.flash(pos)

    def rotate(self, deg: float):
        self.canvas.rotate(deg)

    def zoom(self, factor: float):
        self.canvas.zoom(factor)

    def update(self):
        self.canvas.update()
        super().update()
