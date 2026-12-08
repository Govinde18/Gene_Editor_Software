"""Main application window: multi-file tabs, nav bar, panels, status bar."""

from __future__ import annotations
import os

from PySide6.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QSplitter, QTabWidget,
    QToolBar, QFileDialog, QLabel, QMenu, QMessageBox, QStackedWidget,
    QToolButton, QFrame, QButtonGroup, QSizePolicy, QInputDialog, QDialog,
    QApplication, QDockWidget, QComboBox, QStyle, QProgressDialog,QPlainTextEdit,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QDialogButtonBox,QLineEdit,
)
from PySide6.QtCore import Qt, QSize, QTimer, QSettings, Signal
from PySide6.QtGui import QAction, QKeySequence, QCloseEvent, QShortcut, QPainter,QActionGroup

import ui.theme as theme
from core.engine import CoreEngine
from core.sequence import Sequence, clean_sequence
from ui.map_widget import MapWidget
from ui.sequence_viewer import SequenceViewer
from ui.primer_panel import PrimerPanel
from ui.restriction_panel import RestrictionPanel
from ui.cloning_panel import CloningPanel
from ui.smart_tools_panel import SmartToolsPanel
from ui.feature_panel import FeaturePanel, FeatureEditDialog
from ui.gel_panel import GelPanel
from ui.history_panel import HistoryPanel
from ui.pcr_window import PCRWindow
from ui.welcome import WelcomePage
from ui.document_dialogs import NewSequenceDialog, NotesPanel
from ui.project_sidebar import ProjectSidebar
from ui.alignment_panel import AlignmentPanel
from ui.oligo_annealing_dialog import OligoAnnealingDialog


APP_NAME = "Govinde Gene Editor"
FILE_FILTER = ("Sequence files (*.ab1 *.abi *.scf *.ggetrace *.gge *.ggp *.ggrna *.frn *.gp *.swiss *.ggecollection *.ggealign *.aln *.sto *.phy *.nex *.afa *.embl *.fastq *.fq *.faa *.dna *.gb *.gbk *.genbank *.fasta *.fa *.fna *.seq *.txt);;"
               "DNA document (*.dna);;GenBank (*.gb *.gbk *.genbank);;FASTA (*.fasta *.fa *.fna);;All files (*)")
SAVE_FILTER = "Govinde document (*.gge);;DNA document (*.dna);;GenBank (*.gb *.gbk);;FASTA (*.fasta *.fa)"


def _same_file_path(first,second):
    if os.path.normcase(os.path.abspath(first))==os.path.normcase(os.path.abspath(second)):return True
    try:return os.path.samefile(first,second)
    except OSError:return False

NAV_MAP, NAV_SEQ, NAV_ENZ, NAV_FEAT, NAV_PRIM, NAV_GEL, NAV_CLONE, NAV_SMART, NAV_HIST, NAV_NOTES, NAV_ALIGN = range(11)
NAV_LABELS = ["Map", "Sequence", "Enzymes", "Features", "Primers", "Gel", "Cloning", "Smart Tools", "History", "Notes", "Alignment"]


class _FileTab(QWidget):
    """One open document: its own CoreEngine, map, sequence viewer and panels."""
    title_changed = Signal()
    new_requested = Signal()
    open_requested = Signal()
    example_requested = Signal()
    open_sequence_requested = Signal(object)
    assembly_review_requested = Signal()
    enzyme_set_changed = Signal(str)
    status_message = Signal(str)
    selection_status_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.core = CoreEngine()
        self._nav_index = NAV_MAP
        self._split_view = False
        self._cloning_panel=None;self._cloning_sites={}
        self._map_refresh = QTimer(self)
        self._map_refresh.setSingleShot(True)
        self._map_refresh.setInterval(150)
        self._map_refresh.timeout.connect(self._refresh_after_edit)
        self._build_ui()
        self._connect_core()

    # ------------------------------------------------------------------ #
    def _build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(0, 0, 0, 0)
        root.setSpacing(0)

        # ---- nav bar
        nav = QFrame()
        nav.setProperty("role", "navbar")
        nl = QHBoxLayout(nav)
        nl.setContentsMargins(8, 3, 8, 3)
        nl.setSpacing(2)
        self._nav_group = QButtonGroup(self)
        self._nav_group.setExclusive(True)
        self._nav_buttons: list[QToolButton] = []
        self._view_shortcuts=[]
        primary_views=[NAV_MAP,NAV_SEQ,NAV_ENZ,NAV_FEAT,NAV_PRIM,NAV_HIST]
        for i, label in enumerate(NAV_LABELS):
            b = QToolButton()
            b.setText(label)
            b.setCheckable(True)
            b.setToolTip(label)
            if i in primary_views:
                number=primary_views.index(i)+1
                b.setToolTip(f'{label} (Ctrl+{number})')
            self._nav_group.addButton(b, i)
            self._nav_buttons.append(b)
            if i in primary_views:nl.addWidget(b)
            else:b.hide()
        nl.addStretch()
        self._nav_group.idClicked.connect(self.set_nav)
        self._nav = nav
        self._more_views=QToolButton();self._more_views.setText("More ▾")
        self._more_views.setPopupMode(QToolButton.InstantPopup)
        more=QMenu(self._more_views)
        for index in [NAV_GEL,NAV_CLONE,NAV_SMART,NAV_NOTES,NAV_ALIGN]:
            more.addAction(NAV_LABELS[index],lambda index=index:self.set_nav(index))
        self._more_views.setMenu(more);nl.addWidget(self._more_views)
        self._split_button=QToolButton();self._split_button.setText('Map + Sequence');self._split_button.setCheckable(True)
        self._split_button.setToolTip('Keep the map and sequence visible together; selections remain linked.')
        self._split_button.toggled.connect(self.set_split_view);nl.insertWidget(0,self._split_button)
        self._junction_button=QToolButton();self._junction_button.setText('Junctions')
        self._junction_button.clicked.connect(self.assembly_review_requested)
        self._junction_button.hide();nl.addWidget(self._junction_button)

        # ---- centre
        self._main_split = QSplitter(Qt.Horizontal)
        self._left_split = QSplitter(Qt.Vertical)
        self.map = MapWidget()
        self.seq_viewer = SequenceViewer(self.core)
        self.seq_viewer.sequence_ready.connect(self._restore_editor_context)
        for display in [self.map._view_btn,self.map._display_btn,self.seq_viewer._line_controls.wrap,self.seq_viewer._line_controls.fixed,self.seq_viewer._opt_btn]:
            display.parentWidget().layout().removeWidget(display)
            nl.addWidget(display)
            if hasattr(display,'_gge_icon_binding'):
                display.setProperty('neutralCheckedIcon',True);display._gge_icon_binding.refresh()
        self.map.findChild(QWidget,"mapToolbar").hide()
        self.seq_viewer._view_bar.hide()
        self.seq_viewer.alignment_requested.connect(lambda:self.set_nav(NAV_ALIGN))
        self.seq_viewer.msa_requested.connect(lambda:self.window()._open_msa())
        self.seq_viewer.coverage_requested.connect(lambda:self.window()._open_coverage())
        self._left_split.addWidget(self.map)
        self._left_split.addWidget(self.seq_viewer)
        self._left_split.setSizes([520, 300])
        from ui.document_split_layout import DocumentSplitLayout
        self._split_layout=DocumentSplitLayout(self)
        self._main_split.addWidget(self._left_split)

        self.restriction_panel = RestrictionPanel(self.core)
        self.feature_panel = FeaturePanel(self.core)
        self.feature_panel.set_sequence_viewer(self.seq_viewer)
        self.primer_panel = PrimerPanel(self.core)
        self.primer_panel.set_sequence_viewer(self.seq_viewer)
        self.gel_panel = GelPanel(self.core)
        self._cloning_page=QWidget();cloning_layout=QVBoxLayout(self._cloning_page);cloning_layout.setContentsMargins(0,0,0,0)
        self.smart_panel = SmartToolsPanel(self.core)
        self.smart_panel.set_sequence_viewer(self.seq_viewer)
        self.history_panel = HistoryPanel(self.core)
        self.notes_panel = NotesPanel(self.core)
        self.alignment_panel = AlignmentPanel(self.core)

        self._panels = QStackedWidget()
        self._placeholder_map = QWidget()
        self._placeholder_seq = QWidget()
        panels = [
            self._placeholder_map,    # 0 Map
            self._placeholder_seq,    # 1 Sequence
            self.restriction_panel,   # 2 Enzymes
            self.feature_panel,       # 3 Features
            self.primer_panel,        # 4 Primers
            self.gel_panel,           # 5 Gel
            self._cloning_page,       # 6 Cloning, constructed when opened
            self.smart_panel,         # 7 Smart Tools
            self.history_panel,       # 8 History
            self.notes_panel,
            self.alignment_panel,
        ]
        for p in panels:
            self._panels.addWidget(p)
        self._panels.setMinimumWidth(420)
        self._main_split.addWidget(self._panels)
        self._main_split.setStretchFactor(0, 5)
        self._main_split.setStretchFactor(1, 4)
        self._main_split.setSizes([800, 640])
        self._header = QLabel("No sequence",self)
        self._header.setAlignment(Qt.AlignRight|Qt.AlignVCenter)
        self._header.setMargin(6)
        root.addWidget(nav)
        self._welcome = WelcomePage()
        self._welcome.new_requested.connect(self.new_requested)
        self._welcome.open_requested.connect(self.open_requested)
        self._welcome.example_requested.connect(self.example_requested)
        root.addWidget(self._welcome, 1)
        root.addWidget(self._main_split, 1)
        self._main_split.hide()
        self._header.hide()
        nav.hide()

        # ---- signal wiring between widgets
        self.restriction_panel.sites_changed.connect(self._on_sites_changed)
        self.restriction_panel.site_activated.connect(self._goto)
        self.restriction_panel.set_changed.connect(self.enzyme_set_changed)
        self.map.feature_clicked.connect(self._on_map_feature_clicked)
        self.map.feature_double_clicked.connect(self._edit_feature)
        self.map.position_clicked.connect(self._on_map_position)
        self.map.selection_changed.connect(self._on_map_selection)
        self.map.ranges_requested.connect(self._on_map_ranges)
        self.seq_viewer.selection_changed.connect(self._on_selection)
        self.seq_viewer.selection_parts_changed.connect(self.map.canvas.set_selection_parts)
        self.seq_viewer.feature_selected.connect(self._on_sequence_feature_clicked)
        self.seq_viewer.feature_activated.connect(self._edit_feature)
        self.seq_viewer.primer_selected.connect(self._on_sequence_primer_clicked)
        self.seq_viewer.primer_activated.connect(self.primer_panel.my_primers._edit_primer)
        self.seq_viewer._restriction_panel=self.restriction_panel
        self.seq_viewer.enzymes_requested.connect(lambda:self.set_nav(NAV_ENZ))
        self.seq_viewer.enzyme_review_cut.connect(self._show_reviewed_cut)
        self.seq_viewer.color_mode_changed.connect(self.map.canvas.set_color_mode)
        for title,key in (("Enzyme Sets","enzymes"),("Primer Options","primers"),("DNA Colors","colors")):
            submenu=self.seq_viewer._sidebar_menus[key]
            submenu.setTitle(title);self.map._display_btn.menu().addMenu(submenu)
        self.feature_panel.feature_selected.connect(self.map.select_feature)
        self.feature_panel.goto_requested.connect(self._select_range)
        self.primer_panel.primer_selected.connect(lambda s, e, k: self._select_range(s, e))
        self.primer_panel.pcr_requested.connect(self.open_pcr)
        self.history_panel.construct_requested.connect(self.open_sequence_requested)
        self.smart_panel.region_selected.connect(self._select_range)
        self.smart_panel.position_clicked.connect(self._goto)
        self.history_panel.jump_requested.connect(self._goto)

        self._nav_buttons[NAV_MAP].setChecked(True)
        self.set_nav(NAV_MAP)

    @property
    def cloning_panel(self):
        if self._cloning_panel is None:
            self._cloning_panel=CloningPanel(self.core,self._cloning_page)
            self._cloning_panel.set_sequence_viewer(self.seq_viewer)
            self._cloning_panel.open_sequence.connect(self.open_sequence_requested)
            self._cloning_panel.set_enzyme_sites(self._cloning_sites)
            self._cloning_panel.refresh();self._cloning_page.layout().addWidget(self._cloning_panel)
        return self._cloning_panel

    def _connect_core(self):
        c = self.core
        c.subscribe("sequence_loaded", self._on_loaded)
        c.subscribe("sequence_edited", self._on_edited)
        c.subscribe("features_changed", lambda f: self._annotations_changed())
        c.subscribe("primers_changed", lambda p: self._annotations_changed())
        c.subscribe("dirty_changed", lambda d: self.title_changed.emit())
        c.subscribe("sequence_saved", lambda p: self.title_changed.emit())

    # ------------------------------------------------------------------ #
    # Navigation
    # ------------------------------------------------------------------ #
    def set_nav(self, index: int):
        self._nav_index = index
        if index==NAV_CLONE:self.cloning_panel.ensure_current()
        self._nav_buttons[index].setChecked(True)
        self.map._view_btn.setVisible(index==NAV_MAP)
        self.map._display_btn.setVisible(index==NAV_MAP)
        self.seq_viewer._opt_btn.setVisible(index==NAV_SEQ)
        self.seq_viewer._line_controls.wrap.setVisible(index==NAV_SEQ)
        self.seq_viewer._line_controls.fixed.setVisible(index==NAV_SEQ)
        self._left_split.setVisible(index in (NAV_MAP,NAV_SEQ))
        if index == NAV_MAP:
            self._panels.hide();self.map.show();self.seq_viewer.hide()
        elif index == NAV_SEQ:
            self._panels.hide();self.map.hide();self.seq_viewer.show()
        else:
            self._panels.setCurrentIndex(index);self._panels.show()
        if self._split_view and index in (NAV_MAP,NAV_SEQ):
            self.map.show();self.seq_viewer.show()

    def set_split_view(self,enabled):
        if hasattr(self,'_split_layout'):self._split_layout.remember()
        self._split_view=bool(enabled)
        self._split_button.blockSignals(True);self._split_button.setChecked(self._split_view);self._split_button.blockSignals(False)
        self.set_nav(self._nav_index if self._nav_index in (NAV_MAP,NAV_SEQ) else NAV_SEQ)
        if enabled and hasattr(self,'_split_layout'):self._split_layout.apply()



    def nav_index(self) -> int:
        return self._nav_index

    # ------------------------------------------------------------------ #
    # Core event handlers
    # ------------------------------------------------------------------ #
    def _on_loaded(self, seq: Sequence):
        self._refresh_junction_button()
        self._welcome.hide()
        self._main_split.show()
        self._nav.show()
        self._header.hide()
        self._update_header()
        self.map.set_sequence(seq)
        self.seq_viewer.set_sequence(seq)
        self.title_changed.emit()
        # import primer_bind features that are not yet primers (SnapGene-like behaviour)
        n = 0 if getattr(self,"_skip_primer_import_once",False) else self.primer_panel.my_primers.import_primer_bind_features()
        self._skip_primer_import_once=False
        if n:
            self.status_message.emit(f"Imported {n} primers from primer_bind features")

    def _restore_editor_context(self,seq):
        if seq is self.core.sequence and seq.workspace:
            from core.workspace_state import restore_tab
            try:restore_tab(self,seq.workspace)
            except (ValueError,KeyError):self.status_message.emit('Saved editor context could not be restored; sequence data remains available.')
        if seq is self.core.sequence:
            from ui.view_state import capture_display
            self._saved_display_state=capture_display(self)

    def _update_header(self):
        seq = self.core.sequence
        if seq is not None:
            single=seq.file_metadata.get('strandedness')=='single';unit='bases' if single else 'bp';kind='ssDNA' if single else 'DNA'
            self._header.setText(f"{seq.name}  ({len(seq):,} {unit})   ·   {seq.topology.capitalize()} {kind}")

    def _on_edited(self, seq, cmd=None):
        self._refresh_junction_button()
        self._update_header()
        if cmd is not None and cmd.kind in ("feature", "primer", "notes", "topology","orientation"):
            self.feature_panel.refresh()
            self.primer_panel.my_primers.refresh()
        pos = cmd.position if cmd is not None else None
        self.seq_viewer.sequence_edited(pos)
        if cmd is not None and cmd.kind=="orientation":self.seq_viewer.select_range(0,0)
        if pos is not None:
            self.map.flash(pos)
        self._map_refresh.start()
        self.title_changed.emit()

    def _refresh_junction_button(self):
        from core.assembly_junctions import read_junctions
        sequence=self.core.sequence
        present=sequence is not None and sequence.file_metadata.get('assembly_junctions') is not None
        self._junction_button.setVisible(present)
        self._junction_button.setEnabled(False)
        self._junction_button.setText('Junctions')
        if not present:return
        try:review=read_junctions(sequence)
        except ValueError:
            self._junction_button.setToolTip('Saved junction coordinates no longer match this document. Preview a new assembly to review its boundaries.');return
        self._junction_button.setText(f'Junctions ({len(review["junctions"])})')
        self._junction_button.setToolTip('Review saved assembly boundaries in linked Map and Sequence views.')
        self._junction_button.setEnabled(True)

    def _refresh_after_edit(self):
        self.map.refresh()
        self.title_changed.emit()

    def _annotations_changed(self):
        self.map.refresh()
        self.seq_viewer.annotations_changed()
        self.title_changed.emit()

    def _on_sites_changed(self, sites):
        self.map.set_enzyme_sites(sites)
        self.seq_viewer.set_enzyme_sites(sites)
        self._cloning_sites=sites
        if self._cloning_panel is not None:self._cloning_panel.set_enzyme_sites(sites)

    # ------------------------------------------------------------------ #
    def _goto(self, pos: int):
        self.seq_viewer.goto(pos)
        self.map.flash(pos)
        if self._nav_index == NAV_MAP:
            self.set_nav(NAV_SEQ)

    def _show_reviewed_cut(self,pos):
        self.set_nav(NAV_SEQ)
        self._goto(pos)

    def _select_range(self, start: int, end: int):
        self.seq_viewer.select_range(start, end)
        self.map.set_selection(start, end)

    def _on_selection(self, start: int, end: int):
        self.map.set_selection(start, end if end > start else None)
        self.selection_status_changed.emit()

    def _on_map_feature_clicked(self, feat):
        self.feature_panel.select_feature(feat, show_card=feat is not None)
        if feat is not None:
            self.seq_viewer.select_feature(feat)

    def _on_map_ranges(self,ranges):
        self.seq_viewer.canvas()._clear_annotation_selection()
        self.seq_viewer.canvas()._select_parts(ranges)
        if ranges:self.seq_viewer.canvas().scroll_to(ranges[0][0])
        self.set_nav(NAV_SEQ)

    def _on_map_position(self,position):
        self.seq_viewer.goto(position);self.map.flash(position)

    def _on_map_selection(self,ranges):
        canvas=self.seq_viewer.canvas();canvas._clear_annotation_selection();canvas._select_parts(ranges)
        if ranges:canvas.scroll_to(ranges[0][0])

    def _on_sequence_feature_clicked(self,feat):
        self.feature_panel.select_feature(feat,show_card=False)
        self.map.select_feature(feat)

    def _on_sequence_primer_clicked(self,primer):
        self.primer_panel.my_primers.select_primer(primer,reveal=True)
        self.map.select_feature(None)

    def _edit_feature(self, feat):
        if not feat or not self.core.sequence:
            return
        dlg = FeatureEditDialog(feature=feat, seq_len=len(self.core.sequence), parent=self)
        if dlg.exec() == QDialog.Accepted:
            index=next((index for index,item in enumerate(self.core.sequence.features) if item is feat),None)
            self.core.update_feature(feat, dlg.get_feature())
            if index is not None:self.seq_viewer.canvas().select_feature(self.core.sequence.features[index],scroll=False)

    def open_pcr(self, fwd=None, rev=None):
        if self.core.sequence is None:
            return
        dlg = PCRWindow(self.core, fwd, rev, parent=self.window(),region=self.seq_viewer.get_selected_ranges())
        dlg.open_in_new_tab.connect(self.open_sequence_requested)
        dlg.exec()

    # ------------------------------------------------------------------ #
    @property
    def title(self) -> str:
        name = self.core.display_name
        if self.core.file_path:
            name = os.path.basename(self.core.file_path)
        return ("• " if self.core.dirty else "") + name

    def status_text(self) -> str:
        s = self.core.sequence
        if s is None:
            return "Ready — open a .dna, .gb or .fasta file (Ctrl+O) or create a new sequence (Ctrl+N)"
        unit='bases' if s.file_metadata.get('strandedness')=='single' else 'bp'
        ranges=self.seq_viewer.get_selected_ranges() if self.seq_viewer.canvas().sequence is s else []
        prefix=''
        if ranges:
            coordinates=', '.join(f'{a+1:,}–{b:,}' for a,b in ranges[:3])
            if len(ranges)>3:coordinates+=f', +{len(ranges)-3} segments'
            prefix=f'Selected: {coordinates} ({sum(b-a for a,b in ranges):,} {unit})   |   '
        return prefix+(f"{s.name}   |   {len(s):,} {unit}   |   {s.topology.capitalize()}   |   "
                f"GC {s.gc_content:.1f}%   |   {len(s.features)} features   |   {len(s.primers)} primers")


# ====================================================================== #
class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self._protein_windows=[]
        self._rna_windows=[]
        self._alignment_windows=[]
        self._primer_database_dialog=None
        self._recovery=None
        self._project_search_dialog=None
        self._settings = QSettings("Govinde", APP_NAME)
        from ui import motion
        motion.set_reduced(self._settings.value('appearance/reduced_motion',False,type=bool))
        theme.set_dark(self._settings.value("dark", False, type=bool))
        self.setWindowTitle(APP_NAME)
        self.setMinimumSize(1180, 720)
        self.resize(1500, 920)
        self._build_menu()
        self._build_toolbar()
        self._build_central()
        self._build_status()
        self._restore_geometry()
        from ui.window_geometry import install_owned_window_bounds
        install_owned_window_bounds(self)
        self.new_tab()
        theme.subscribe(self._on_theme_changed)
        self._on_theme_changed()

    # ------------------------------------------------------------------ #
    # Tabs
    # ------------------------------------------------------------------ #
    @property
    def core(self) -> CoreEngine:
        return self.current_tab().core

    def current_tab(self) -> _FileTab:
        return self._tabs.currentWidget()

    def current_viewer(self):
        return self.current_tab().seq_viewer

    def new_tab(self, sequence: Sequence | None = None, file_path: str | None = None, description="Opened product", import_primers=True) -> _FileTab:
        tab = _FileTab()
        tab.new_requested.connect(self._new_sequence)
        tab.open_requested.connect(self._open_file)
        tab.example_requested.connect(self._open_example)
        tab.title_changed.connect(lambda t=tab: self._update_tab_title(t))
        tab.open_sequence_requested.connect(lambda s: self.new_tab(sequence=s))
        tab.assembly_review_requested.connect(self._show_assembly_review)
        tab.core.subscribe("sequence_saved",lambda *_:self._forget_recovery(tab) if not tab.core.dirty else None)
        def capture_workspace():
            if tab.core.sequence is not None:
                from core.workspace_state import capture_tab
                tab.core.sequence.workspace=capture_tab(tab)
        tab.core.subscribe('before_save',capture_workspace)
        def remember_saved_display(*_):
            if not (tab.core.file_path or '').lower().endswith('.gge'):return
            from ui.view_state import capture_display
            tab._saved_display_state=capture_display(tab)
        tab.core.subscribe('sequence_saved',remember_saved_display)
        tab.enzyme_set_changed.connect(self._update_enzyme_button)
        tab.status_message.connect(lambda m: self._status.showMessage(m, 4000))
        tab.selection_status_changed.connect(lambda t=tab:self._refresh_selection_status(t))
        idx = self._tabs.addTab(tab, "Untitled")
        self._tabs.setCurrentIndex(idx)
        if sequence is not None:
            tab._skip_primer_import_once=not import_primers
            tab.core.set_sequence(sequence, file_path, description)
            if file_path is None:
                tab.core._set_dirty(True)
        self._update_tab_title(tab)
        return tab

    def _update_tab_title(self, tab: _FileTab):
        idx = self._tabs.indexOf(tab)
        if idx >= 0:
            self._tabs.setTabText(idx, tab.title)
            self._tabs.setTabToolTip(idx, tab.core.file_path or "")
        if tab is self.current_tab():
            self._refresh_window_state()

    def _refresh_selection_status(self,tab):
        if tab is self.current_tab():
            text=tab.status_text();self._status_label.setText(text);self._status_label.setToolTip(text)
        self._refresh_modified_state()

    def _modified_documents(self):
        dna=[self._tabs.widget(index) for index in range(self._tabs.count())
             if self._tabs.widget(index).core.sequence is not None and self._tabs.widget(index).core.dirty]
        proteins=[workspace for workspace in self._protein_windows
                  if not getattr(workspace,"_closed_document",False) and workspace.document.dirty]
        rna=[w for w in self._rna_windows if not getattr(w,'_closed_document',False) and w.document.dirty]
        alignments=[w for w in self._alignment_windows if not getattr(w,'_closed_document',False) and w.document.dirty]
        traces=[w for w in getattr(self,'_trace_windows',[]) if not w._closed_document and w.dirty]
        return dna+proteins+rna+alignments+traces

    def _refresh_modified_state(self):
        if hasattr(self,"_project"):self._project.update_modified(len(self._modified_documents()))

    def _save_all(self):
        return self._save_documents(self._modified_documents())

    def _save_documents(self,documents):
        if getattr(self,"_saving_all",False):return False
        self._saving_all=True;saved=0;completed=True
        try:
            for widget in documents:
                if hasattr(widget,"core"):
                    index=self._tabs.indexOf(widget)
                    if index<0 or not widget.core.dirty:continue
                    self._tabs.setCurrentIndex(index)
                    success=self._save(widget)
                elif getattr(widget,'_trace_document',False):
                    if widget._closed_document or not widget.dirty:continue
                    success=widget.save_trace()
                else:
                    if getattr(widget,"_closed_document",False) or not widget.document.dirty:continue
                    success=widget.save()
                if not success:completed=False;break
                saved+=1
        finally:
            self._saving_all=False;self._refresh_modified_state()
        self._status.showMessage(f"Saved {saved} document{'s' if saved!=1 else ''}"+
            ("; saving stopped. Remaining modified documents are still open." if not completed else ""),8000)
        return completed

    def _review_modified(self):
        from ui.modified_documents import ModifiedDocumentsDialog
        documents=self._modified_documents()
        if not documents:self._status.showMessage("All open documents are saved",4000);return
        dialog=ModifiedDocumentsDialog(documents,self)
        result=dialog.exec()
        if result==QDialog.Accepted:self._save_documents(dialog.selected_documents())
        elif result==2 and dialog.target is not None:
            if hasattr(dialog.target,"core"):self._tabs.setCurrentIndex(self._tabs.indexOf(dialog.target))
            else:dialog.target.show();dialog.target.raise_();dialog.target.activateWindow()
        dialog.deleteLater()

    def _refresh_window_state(self):
        tab = self.current_tab()
        if tab is None:
            return
        if self._toolbar.parentWidget() is not tab:
            self._toolbar.setParent(tab);tab.layout().insertWidget(0,self._toolbar);self._toolbar.show()
        self.setWindowTitle(f"{tab.title} — {APP_NAME}")
        self._refresh_selection_status(tab)
        unit='bases' if tab.core.sequence is not None and tab.core.sequence.file_metadata.get('strandedness')=='single' else 'bp'
        self._toolbar_title.setText(f"{tab.core.display_name}  ({tab.core.seq_len:,} {unit})" if tab.core.sequence is not None else "")
        self._update_enzyme_button(tab.restriction_panel.current_set())
        self._act_undo.setEnabled(tab.core.can_undo)
        self._act_redo.setEnabled(tab.core.can_redo)
        self._act_reverse_document.setEnabled(tab.core.seq_len>0)
        self._act_rotate_origin.setEnabled(tab.core.seq_len>0 and tab.core.sequence.is_circular)
        self._tb_edit.blockSignals(True)
        self._tb_edit.setChecked(tab.seq_viewer.is_edit_mode())
        self._tb_edit.blockSignals(False)
        if hasattr(self, "_project"):
            self._project.update_documents([self._tabs.widget(i).title for i in range(self._tabs.count())], self._tabs.currentIndex())
        self._edit_act.blockSignals(True)
        self._edit_act.setChecked(tab.seq_viewer.is_edit_mode())
        self._edit_act.blockSignals(False)

    def _close_tab(self, index: int):
        tab: _FileTab = self._tabs.widget(index)
        if tab.core.dirty:
            r = QMessageBox.question(self, "Unsaved changes",
                                     f"“{tab.core.display_name}” has unsaved changes. Save before closing?",
                                     QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel)
            if r == QMessageBox.Cancel:
                return
            if r == QMessageBox.Save and not self._save(tab):
                return
        self._forget_recovery(tab)
        self._tabs.removeTab(index)
        tab.deleteLater()
        if self._tabs.count() == 0:
            self.new_tab()
        self._refresh_modified_state()

    # ------------------------------------------------------------------ #
    # UI construction
    # ------------------------------------------------------------------ #
    def _build_menu(self):
        mb = self.menuBar()

        fm = mb.addMenu("&File")
        self._add(fm, "&New Sequence…", "Ctrl+N", self._new_sequence)
        self._add(fm, "New Protein…", None, self._new_protein)
        self._add(fm,'New RNA…',None,self._new_rna)
        self._add(fm, "New &Tab", "Ctrl+Alt+N", lambda: self.new_tab())
        self._add(fm, "&Open…", QKeySequence.Open, self._open_file)
        self._add(fm, "Open Protein…", None, self._open_protein)
        self._add(fm, "Import Multiple Sequences…", None, self._import_collection)
        self._add(fm,'Import Multiple Protein Sequences…',None,self._import_protein_collection)
        self._add(fm,'Import from NCBI…',None,self._import_ncbi)
        self._add(fm,'Save Open Documents as Collection…',None,self._save_collection)
        self._add(fm,'Open Saved Collection…',None,lambda:self._open_collection())
        self._add(fm, "Recover Documents…", None, self._review_recovery)
        self._add(fm, "Open Project Folder…", None, lambda: self._project.choose_folder())
        self._add(fm,'Open Document Overview…',None,self._open_document_overview)
        self._add(fm, "Open Example", None, self._open_example)
        self._recent_menu = fm.addMenu("Open &Recent")
        self._rebuild_recent()
        fm.addSeparator()
        self._add(fm, "&Save", QKeySequence.Save, lambda: self._save(self.current_tab()))
        self._add(fm, "Save All", "Ctrl+Alt+S", self._save_all)
        self._add(fm, "Review Unsaved Documents…", None, self._review_modified)
        self._add(fm, "Save &As…", "Ctrl+Shift+S", lambda: self._save_as(self.current_tab()))
        exp = fm.addMenu("&Export")
        self._add(exp, "GenBank…", None, lambda: self._export("gb"))
        self._add(exp, "FASTA…", None, lambda: self._export("fasta"))
        self._add(exp, "DNA document (.dna)…", None, lambda: self._export("dna"))
        self._add(exp,'EMBL…',None,lambda:self._export('embl'))
        self._add(exp,'FASTQ (original matching qualities)…',None,lambda:self._export('fastq'))
        self._add(exp, "Publication Figure / Sequence Layout…", None, self._export_map)
        self._act_print=self._add(fm,"Print / Page Layout…","Ctrl+P",self._print_view)
        fm.addSeparator()
        self._add(fm, "&Close Tab", "Ctrl+W", lambda: self._close_tab(self._tabs.currentIndex()))
        self._add(fm, "&Quit", QKeySequence.Quit, self.close)

        em = mb.addMenu("&Edit")
        from ui.keyboard_shortcuts import editing_command
        self._act_undo = self._add(em, "&Undo", QKeySequence.Undo, lambda: editing_command(self,'undo'))
        self._act_redo = self._add(em, "&Redo", "Ctrl+Y", lambda: editing_command(self,'redo'))
        self._act_redo.setShortcuts([QKeySequence('Ctrl+Y'),QKeySequence('Ctrl+Shift+Z')])
        em.addSeparator()
        self._edit_act = self._add(em, "Edit &Mode", "F2", self._toggle_edit_mode, checkable=True)
        self._act_cut=self._add(em,"Cu&t",QKeySequence.Cut,lambda:editing_command(self,'cut'))
        self._act_copy=self._add(em, "&Copy", QKeySequence.Copy, lambda:editing_command(self,'copy'))
        self._act_paste=self._add(em,"&Paste",QKeySequence.Paste,lambda:editing_command(self,'paste'))
        self._add(em,"Copy Reverse Complement",'Ctrl+Shift+C',lambda:editing_command(self,'copy_reverse_complement'))
        self._add(em,"Paste Reverse Complement",'Ctrl+Shift+V',lambda:editing_command(self,'paste_reverse_complement'))
        self._add(em, "Select &All", QKeySequence.SelectAll, lambda:editing_command(self,'select_all'))
        self._add(em,'Select Range…','Ctrl+Shift+.',self._select_range_dialog)
        self._add(em,'Go To…','Ctrl+G',self._focus_goto)
        self._add(em, "&Find…", QKeySequence.Find, self._focus_find)
        self._add(em,'Find Protein Sequence…','Ctrl+Alt+F',lambda:self._focus_find_mode('Protein'))
        self._add(em,'Find Enzyme / Feature / Primer…','Ctrl+Shift+F',lambda:self._focus_find_mode('Annotations'))
        self._add(em,"Find in Project…","Ctrl+Alt+Shift+F",self._open_project_search)
        em.addSeparator()
        self._add(em, "Insert / Replace Bases…", "Ctrl+I", self._insert_dialog)
        self._add(em, "Add &Feature from Selection…", None, lambda: self.current_tab().feature_panel._add_feature())
        self._add(em, "Add &Primer from Selection…", "Ctrl+Shift+P", lambda: self.current_tab().primer_panel.my_primers._from_selection())

        vm = mb.addMenu("&View")
        self._view_menu = vm
        primary=[NAV_MAP,NAV_SEQ,NAV_ENZ,NAV_FEAT,NAV_PRIM,NAV_HIST]
        for i in primary+[i for i in range(len(NAV_LABELS)) if i not in primary]:
            action=self._add(vm, NAV_LABELS[i], f'Ctrl+{primary.index(i)+1}' if i in primary else None, lambda _=False, i=i: self._select_view(i))
            if i in primary:
                number=primary.index(i)+1;action.setShortcuts([QKeySequence(f'Ctrl+{number}'),QKeySequence(f'Alt+{number}')])
        self._add(vm,'Previous View','Ctrl+[',lambda:self._cycle_view(-1))
        self._add(vm,'Next View','Ctrl+]',lambda:self._cycle_view(1))
        self._add(vm,'Split Window','Ctrl+/',lambda:self.current_tab()._split_button.toggle())
        focus=self._add(vm,'Focus Sequence on Region','Ctrl+Alt+Z',self._focus_sequence_region)
        focus.setShortcuts(['Ctrl+Alt+Z','Ctrl+Alt+='])
        display=vm.addMenu("Sequence Display")
        for label,key in [("Show Enzymes","enzymes"),("Show Features","features"),("Show Primers","primers"),("Show Translations and ORFs","translations"),("Show Colors","colors"),("Show Alignment Controls","alignments"),("Show Minimap","minimap")]:
            self._add(display,label,None,lambda checked=False,key=key:self._toggle_display(key))
        self._add(display,'Use 3-Letter Amino Acid Codes','Ctrl+Alt+3',self._toggle_amino_codes)
        vm.addSeparator()
        self._add(vm, "Set Topology: &Circular", None, lambda: self.core.set_topology("circular"))
        self._add(vm, "Set Topology: &Linear", None, lambda: self.core.set_topology("linear"))
        vm.addSeparator()
        from ui.sequence_font_controls import zoom_active,fill_menu,active_sequence,reset_active
        self._add(vm, "Zoom &In", "Ctrl+=", lambda:zoom_active(self,1)).setShortcuts(['Ctrl+=','Ctrl++'])
        self._add(vm, "Zoom &Out", "Ctrl+-", lambda:zoom_active(self,-1))
        font_menu=self._sequence_font_menu=vm.addMenu('Font Size')
        font_menu._normal_action=self._add(font_menu,'Normal','Ctrl+0',lambda:reset_active(self),checkable=True)
        self.addAction(font_menu._normal_action)
        font_menu.aboutToShow.connect(lambda:fill_menu(font_menu,lambda:active_sequence(self)))
        self._add(vm, "Rotate Map CW", None, lambda: self.current_tab().map.rotate(15))
        self._add(vm, "Rotate Map CCW", None, lambda: self.current_tab().map.rotate(-15))
        self._add(vm,"Reset Map View",None,lambda:self.current_tab().map.canvas.reset_view())
        vm.addSeparator()
        self._theme_act = self._add(vm, "&Dark Mode", "Ctrl+Shift+D", self._toggle_theme, checkable=True)
        self._toolbar_menu=vm.addMenu('Toolbars')
        self._toolbar_style_group=QActionGroup(self);self._toolbar_style_group.setExclusive(True)
        self._toolbar_mode_actions={}
        for label,mode in [('Icons and Text','icons_text'),('Icons Only','icons'),('Text Only','text')]:
            action=self._add(self._toolbar_menu,label,None,lambda checked=False,mode=mode:self._set_toolbar_display(mode),checkable=True)
            self._toolbar_style_group.addAction(action);self._toolbar_mode_actions[mode]=action
        self._toolbar_menu.addSeparator()
        self._toolbar_small_action=self._add(self._toolbar_menu,'Use Small Size',None,self._set_toolbar_small,checkable=True)
        self._reduced_motion_act=self._add(vm,'Reduce Motion',None,self._set_reduced_motion,checkable=True)
        from ui import motion
        self._reduced_motion_act.setChecked(motion.reduced())

        enzymes=self._enzymes_menu=mb.addMenu("&Enzymes")
        self._add(enzymes,"Choose Enzymes…",'Ctrl+E',lambda:self.current_tab().set_nav(NAV_ENZ))
        enzyme_sets=enzymes.addMenu("Enzyme Sets")
        enzyme_sets.aboutToShow.connect(lambda:self._fill_enzyme_sets(enzyme_sets))
        self._add(enzymes,"Show Enzymes",None,lambda:self._toggle_display("enzymes"))
        self._add(enzymes,'Review Enzymes in Entire DNA…','Ctrl+Shift+E',lambda:self.current_tab().seq_viewer.review_enzyme_document())
        self._add(enzymes,"Simulate Restriction Digest…",None,lambda:self.current_tab().set_nav(NAV_GEL))
        features=mb.addMenu("&Features")
        self._add(features,"Add Feature…",'Ctrl+T',lambda:self._add_annotation('feature'))
        self._add(features,"Edit Selected Feature…",None,lambda:self.current_tab().feature_panel._edit_feature())
        self._add(features,'Duplicate Feature…','Ctrl+Shift+T',lambda:self._duplicate_annotation('feature'))
        self._add(features,"Show Features",None,lambda:self._toggle_display("features"))
        self._add(features,"Feature List",None,lambda:self.current_tab().set_nav(NAV_FEAT))
        self._add(features,"Detect Common Features…",None,self._detect_common_features)
        self._add(features,'Review Detected Coding Order…',None,self._review_detected_coding_order)
        primers=mb.addMenu("&Primers")
        self._add(primers,'Add Primer…','Ctrl+R',lambda:self._add_annotation('primer'))
        self._add(primers,'Edit Primer…',None,lambda:self.current_tab().primer_panel.my_primers._edit())
        self._add(primers,'Duplicate Primer…','Ctrl+Shift+R',lambda:self._duplicate_annotation('primer'))
        self._add(primers,'Primer Database…',None,self._open_primer_database)
        self._add(primers,"Add Primer from Selection…",None,lambda:self.current_tab().primer_panel.my_primers._from_selection())
        self._add(primers,"Design Primers…",None,lambda:self._show_primer_tool(1))
        self._add(primers,"Analyze Primer…",None,lambda:self._show_primer_tool(2))
        self._add(primers,"Show Primers",None,lambda:self._toggle_display("primers"))
        self._add(primers,"Primer List",None,lambda:self.current_tab().set_nav(NAV_PRIM))
        am = self._actions_menu = mb.addMenu("&Actions")
        self._cloning_menus={}
        def cloning_menu(label,index,action):
            menu=am.addMenu(label);self._cloning_menus[index]=menu
            self._add(menu,action,None,lambda checked=False,index=index:self._show_cloning_tool(index))
            return menu
        restriction=cloning_menu('Restriction and Insertion Cloning',2,'Insert Fragment…')
        self._add(restriction,'Restriction Digest / Gel…',None,lambda:self.current_tab().set_nav(NAV_GEL))
        self._add(am,'PCR…','Ctrl+D',lambda:self.current_tab().open_pcr())
        self._add(am,'Overlap Extension PCR…',None,lambda:self._molecular_tools(0))
        mutations=am.addMenu('Mutagenesis')
        for title,index in (('Primer-Directed PCR…',1),('Defined Mutation and Primers…',2),('Silent Restriction-Site Editing…',3)):
            self._add(mutations,title,'Ctrl+J' if index==1 else None,lambda checked=False,index=index:self._molecular_tools(index))
        for label,index,action in [('Gateway Cloning',6,'BP / LR Recombination…'),('Gibson Assembly',0,'Insert Fragment…'),('Golden Gate Assembly',4,'Insert Fragment…'),('In-Fusion Cloning',1,'Insert Fragment…'),('NEBuilder HiFi DNA Assembly',5,'Insert Fragment…'),('TA or GC Cloning',3,'Insert Fragment…'),('TOPO Cloning',7,'Insert Fragment…')]:
            submenu=cloning_menu(label,index,action)
            if index==0:
                self._add(submenu,'Insert Multiple Fragments…',None,lambda:self._show_cloning_tool(0,gibson_mode=1))
                self._add(submenu,'Assemble Multiple Fragments…',None,lambda:self._show_cloning_tool(0,gibson_mode=2))
            if index==1:
                self._add(submenu,'Insert Multiple Fragments…',None,lambda:self._show_cloning_tool(1,gibson_mode=1))
            if index==5:
                self._add(submenu,'Insert Multiple Fragments…',None,lambda:self._show_cloning_tool(5,gibson_mode=1))
                self._add(submenu,'Assemble Multiple Fragments…',None,lambda:self._show_cloning_tool(5,gibson_mode=2))
            if index==4:
                self._add(submenu,'Insert Multiple Fragments…',None,lambda:self._show_cloning_tool(4,golden_gate_mode=1))
                self._add(submenu,'Assemble Multiple Fragments…',None,lambda:self._show_cloning_tool(4,golden_gate_mode=2))
                self._add(submenu,'Golden Gate Settings…',None,self._golden_gate_settings)
            if index==6:self._add(submenu,'MultiSite LR Recombination…',None,self._open_multisite)
        am.addSeparator()
        self._add(am,'Assembly Junction Review…',None,self._show_assembly_review)
        self._add(am,'DNA Preparation and End Chemistry…',None,self._edit_chemistry)
        self._add(am,'Anneal Oligos…',None,self._anneal_oligos)
        self._add(am,'Make RNA…',None,self._transcribe_rna)
        self._add(am,'Make Protein…','Ctrl+K',self._make_protein)
        self._add(am,'Make DNA from Selection…',None,self._extract_selected_dna)
        self._act_reverse_document=self._add(am,'Reverse Complement Entire DNA…','Ctrl+Alt+Left',lambda:self._orient_document('reverse_complement'))
        self._act_rotate_origin=self._add(am,'Set Circular Sequence Start…','Ctrl+Alt+0',lambda:self._orient_document('rotate_origin'))
        self._add(am,'Add Feature from Selection…',None,lambda:self.current_tab().feature_panel._add_feature())
        self._add(am,'Add Primer from Selection…',None,lambda:self.current_tab().primer_panel.my_primers._from_selection())
        tm = mb.addMenu("&Tools")
        self._add(tm, "View Sanger Chromatogram…", None, self._open_chromatogram)
        self._add(tm,'Assemble Sequencing Reads…',None,self._open_contigs)
        self._add(tm,'CRISPR Guide Design…',None,self._open_crispr)
        self._add(tm,"Thermodynamic / Degenerate Primer Analysis…",None,lambda:self._molecular_tools(4))
        self._add(tm, "Multiple Sequence Alignment…", None, self._open_msa)
        self._add(tm, "Align DNA to Reference…", None, lambda: self.current_tab().set_nav(NAV_ALIGN))
        self._add(tm, "Read Coverage and Differences…", None, self._open_coverage)
        self._add(tm, "Document Notes", None, lambda: self.current_tab().set_nav(NAV_NOTES))
        self._add(tm, "&PCR…", None, lambda: self.current_tab().open_pcr())
        self._add(tm, "Simulate &Gel", None, lambda: self.current_tab().set_nav(NAV_GEL))
        self._add(tm, "Find &ORFs", None, self._find_orfs)
        self._add(tm, "&Reverse Complement Selection", None, self._revcomp_selection)
        self._add(tm, "&Cloning", None, lambda: self.current_tab().set_nav(NAV_CLONE))

        self._window_menu=mb.addMenu("&Window")
        self._window_menu.aboutToShow.connect(self._fill_window_menu)
        self._next_document=QAction('Next Document',self);self._next_document.setShortcuts([QKeySequence('Ctrl+Shift+]'),QKeySequence('Ctrl+Tab')]);self._next_document.triggered.connect(lambda:self._cycle_document(1));self.addAction(self._next_document)
        self._previous_document=QAction('Previous Document',self);self._previous_document.setShortcuts([QKeySequence('Ctrl+Shift+['),QKeySequence('Ctrl+Shift+Tab')]);self._previous_document.triggered.connect(lambda:self._cycle_document(-1));self.addAction(self._previous_document)
        for number in range(1,10):
            action=QAction(f'Document {number}',self);action.setShortcut(f'Ctrl+Shift+{number}');action.triggered.connect(lambda checked=False,number=number:self._select_document(number-1));self.addAction(action)
        hm = mb.addMenu("&Help")
        self._add(hm, "&Keyboard Shortcuts", None, self._show_shortcuts)
        self._add(hm, "Capabilities and Known Limitations…", None, self._show_capabilities)
        self._add(hm, "Copy Support Information", None, self._copy_support_information)
        self._add(hm, "&About", None, self._show_about)

    def _add(self, menu, text, shortcut, slot, checkable=False) -> QAction:
        act = QAction(text, self)
        if shortcut:
            act.setShortcut(shortcut)
        act.setCheckable(checkable)
        act.triggered.connect(slot)
        menu.addAction(act)
        if not hasattr(self,'_shortcut_commands'):self._shortcut_commands=[]
        path=[text.replace('&','')];container=menu
        while isinstance(container,QMenu):
            path.append(container.title().replace('&',''));container=container.parentWidget()
        self._shortcut_commands.append((' → '.join(reversed(path)),act))
        return act

    def _build_toolbar(self):
        from ui.view_icons import view_icon
        tb = QToolBar("Main")
        tb.setMovable(False)
        tb.setIconSize(QSize(18, 18))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        self._toolbar=tb
        for text, tip, slot in (("Save", "Save (Ctrl+S)", lambda: self._save(self.current_tab())),):
            a = QAction(text, self); a.setToolTip(tip); a.triggered.connect(slot)
            a.setIcon(view_icon('save'));a.setProperty('iconKind','save');tb.addAction(a)
        tb.addSeparator()
        self._act_undo.setIcon(view_icon('undo'));self._act_undo.setProperty('iconKind','undo')
        self._act_redo.setIcon(view_icon('redo'));self._act_redo.setProperty('iconKind','redo')
        tb.addAction(self._act_undo)
        tb.addAction(self._act_redo)
        tb.addSeparator()
        for label,action in [('Cut',self._act_cut),('Copy',self._act_copy),('Paste',self._act_paste),('Print',self._act_print)]:
            action.setIcon(view_icon(label.lower()));action.setIconText(label);action.setProperty('iconKind',label.lower());tb.addAction(action)
        tb.addSeparator()
        self._tb_edit = QAction("Edit", self)
        self._tb_edit.setIcon(view_icon("edit"))
        self._tb_edit.setProperty("iconKind","edit")
        self._tb_edit.setCheckable(True)
        self._tb_edit.setToolTip("Toggle sequence edit mode (F2)")
        self._tb_edit.triggered.connect(self._toggle_edit_mode)
        tb.addAction(self._tb_edit)
        tb.addSeparator()
        spacer = QWidget(); spacer.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred)
        spacer.setStyleSheet("background: transparent;")
        tb.addWidget(spacer)
        self._toolbar_title=QLabel("");self._toolbar_title.setMargin(8);tb.addWidget(self._toolbar_title)
        self._tb_theme = QAction("Dark", self)
        self._tb_theme.setIcon(view_icon('theme'));self._tb_theme.setProperty('iconKind','theme')
        self._tb_theme.setToolTip("Toggle dark / light theme (Ctrl+Shift+D)")
        self._tb_theme.triggered.connect(self._toggle_theme)
        tb.addAction(self._tb_theme)
        tb.setContextMenuPolicy(Qt.CustomContextMenu)
        tb.customContextMenuRequested.connect(lambda point:self._toolbar_menu.popup(tb.mapToGlobal(point)))
        mode=str(self._settings.value('appearance/toolbar_mode','icons_text'))
        self._set_toolbar_display(mode if mode in self._toolbar_mode_actions else 'icons_text',persist=False)
        self._set_toolbar_small(self._settings.value('appearance/toolbar_small',True,type=bool),persist=False)

    def _set_toolbar_display(self,mode,persist=True):
        styles={'icons_text':Qt.ToolButtonTextUnderIcon,'icons':Qt.ToolButtonIconOnly,'text':Qt.ToolButtonTextOnly}
        if mode not in styles:raise ValueError('Unsupported toolbar display mode')
        self._toolbar.setToolButtonStyle(styles[mode]);self._toolbar_mode_actions[mode].setChecked(True)
        if persist:self._settings.setValue('appearance/toolbar_mode',mode)

    def _set_toolbar_small(self,enabled,persist=True):
        self._toolbar.setIconSize(QSize(18,18) if enabled else QSize(24,24));self._toolbar_small_action.setChecked(bool(enabled))
        if persist:self._settings.setValue('appearance/toolbar_small',bool(enabled))

    def _set_reduced_motion(self,enabled,persist=True):
        from ui import motion
        motion.set_reduced(enabled);self._reduced_motion_act.setChecked(bool(enabled))
        if persist:self._settings.setValue('appearance/reduced_motion',bool(enabled))

    def _build_central(self):
        self._tabs = QTabWidget()
        self._tabs.setTabsClosable(True)
        self._tabs.setMovable(True)
        self._tabs.setDocumentMode(True)
        self._tabs.tabCloseRequested.connect(self._close_tab)
        self._tabs.currentChanged.connect(lambda _: self._refresh_window_state())
        self.setCentralWidget(self._tabs)
        dock = QDockWidget("Project", self)
        dock.setObjectName("projectDock")
        self._project = ProjectSidebar()
        self._project.path_requested.connect(self.open_path)
        self._project.open_requested.connect(self._open_file)
        self._project.document_requested.connect(self._tabs.setCurrentIndex)
        self._project.save_all_requested.connect(self._save_all)
        self._project.review_modified_requested.connect(self._review_modified)
        self._project.project_search_requested.connect(self._open_project_search)
        dock.setWidget(self._project)
        titlebar=QWidget(dock);titlebar.setFixedHeight(0);dock.setTitleBarWidget(titlebar)
        dock.setMinimumWidth(200)
        self.addDockWidget(Qt.LeftDockWidgetArea, dock)
        self.resizeDocks([dock], [230], Qt.Horizontal)
        self._view_menu.addAction(dock.toggleViewAction())
        self.setAcceptDrops(True)

    def _build_status(self):
        self._status = self.statusBar()
        self._status_label = QLabel("")
        self._status_label.setTextFormat(Qt.PlainText)
        self._status_label.setMinimumWidth(0)
        self._status_label.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Preferred)
        self._status.addWidget(self._status_label, 1)
        self._enzyme_btn = QToolButton()
        self._enzyme_btn.setText("Unique 6+ Cutters ▾")
        self._enzyme_btn.setToolTip("Enzyme set shown on the map — click to change")
        self._enzyme_btn.setPopupMode(QToolButton.InstantPopup)
        self._enzyme_btn.setCursor(Qt.PointingHandCursor)
        self._enzyme_btn.clicked.connect(self._show_enzyme_menu)
        self._status.addPermanentWidget(self._enzyme_btn)
        self._enzyme_btn.setMenu(QMenu(self._enzyme_btn))
        self._enzyme_btn.menu().aboutToShow.connect(self._fill_enzyme_menu)

    def _fill_enzyme_menu(self):
        menu = self._enzyme_btn.menu()
        menu.clear()
        panel = self.current_tab().restriction_panel
        for name in panel.set_names():
            act = menu.addAction(name)
            act.setCheckable(True)
            act.setChecked(name == panel.current_set())
            act.triggered.connect(lambda _=False, n=name: self._choose_enzyme_set(n))
        menu.addSeparator()
        menu.addAction("Open Enzymes panel…").triggered.connect(lambda: self.current_tab().set_nav(NAV_ENZ))

    def _show_enzyme_menu(self):
        self._enzyme_btn.showMenu()

    def _choose_enzyme_set(self, name: str):
        self.current_tab().restriction_panel.select_set(name)
        self._update_enzyme_button(name)

    def _update_enzyme_button(self, name: str):
        self._enzyme_btn.setText(f"{name} ▾")

    # ------------------------------------------------------------------ #
    # Theme
    # ------------------------------------------------------------------ #
    def _toggle_theme(self):
        theme.toggle()
        self._settings.setValue("dark", theme.is_dark())

    def _on_theme_changed(self):
        from ui.view_icons import view_icon
        for action in self._toolbar.actions():
            if action.property("iconKind"):action.setIcon(view_icon(action.property("iconKind")))
        dark = theme.is_dark()
        self._theme_act.blockSignals(True)
        self._theme_act.setChecked(dark)
        self._theme_act.blockSignals(False)
        self._tb_theme.setText("Light" if dark else "Dark")
        for i in range(self._tabs.count()):
            t = self._tabs.widget(i)
            t.map.update()
            t.seq_viewer.canvas().viewport().update()
            # Each panel recolors its existing records through its own theme
            # subscription. Rebuilding here discards row selection and scroll.

    # ------------------------------------------------------------------ #
    # File operations
    # ------------------------------------------------------------------ #
    def _fill_enzyme_sets(self,menu):
        menu.clear()
        for name in self.current_tab().restriction_panel.set_names():
            menu.addAction(name,lambda name=name:self._choose_enzyme_set(name))

    def _show_primer_tool(self,index):
        self.current_tab().set_nav(NAV_PRIM)
        self.current_tab().primer_panel._tabs.setCurrentIndex(index)

    def _anneal_oligos(self):
        dialog = OligoAnnealingDialog(self)
        dialog.open_in_new_tab.connect(lambda sequence: self.new_tab(sequence=sequence))
        dialog.exec()

    def _golden_gate_settings(self):
        self.current_tab().cloning_panel._gg._enzyme_settings()

    def _show_cloning_tool(self,index,gibson_mode=None,golden_gate_mode=None):
        from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QCheckBox,QPushButton
        panel=self.current_tab().cloning_panel
        tabs=panel._tabs;tool=panel._methods[index];position=tabs.indexOf(tool);title=tabs.tabText(position)
        panel.refresh()
        if index in (0,1,5):tool.gibson.set_mode(0 if gibson_mode is None else gibson_mode)
        if index==4:
            tool.activate_mode(0 if golden_gate_mode is None else golden_gate_mode)
            if golden_gate_mode!=2:tool.golden.use_main_selection(automatic=True)
        if index in (0,1,5) and gibson_mode!=2:tool.use_selection()
        if index in (0,5) and gibson_mode==2 and not tool._insert.text.toPlainText().strip():
            source=tool.core.sequence
            if source is not None:
                tool._insert.name.setText(source.name);tool._insert.text.setPlainText(source.seq);tool._insert._source_sequence=source.clone()
                tool._insert.source_changed.emit();tool._insert._use_selection()
        blocked=tabs.blockSignals(True)
        try:tabs.removeTab(position)
        finally:tabs.blockSignals(blocked)
        dialog=QDialog(self);dialog.setWindowTitle(title);dialog.resize(1100,760)
        layout=QVBoxLayout(dialog);layout.setContentsMargins(8,8,8,8);layout.addWidget(tool,1);tool.show()
        row=QHBoxLayout();keep=QCheckBox("Keep cloning window open");row.addWidget(keep);row.addStretch()
        close=QPushButton("Close");close.clicked.connect(dialog.reject);row.addWidget(close);layout.addLayout(row)
        compact=getattr(getattr(tool,'gibson',None),'fragment_controls',None) if index==0 else None
        def compact_stage(stage):
            if compact is not None:
                active=stage in (0,1);compact.cancel.setVisible(active);compact.close_after.show();keep.setVisible(not active);close.setVisible(not active)
        if compact is not None:
            compact.close_after.setChecked(not keep.isChecked())
            compact.close_after.toggled.connect(lambda checked:keep.setChecked(not checked))
            keep.toggled.connect(lambda checked:compact.close_after.setChecked(not checked))
            tool._workflow.tabs.currentChanged.connect(compact_stage);compact_stage(tool._workflow.tabs.currentIndex())
        def assembled(*_):
            if not keep.isChecked():dialog.accept()
        tool.product_ready.connect(assembled)
        try:dialog.exec()
        finally:
            tool.product_ready.disconnect(assembled)
            if compact is not None:
                tool._workflow.tabs.currentChanged.disconnect(compact_stage)
                compact.close_after.toggled.disconnect();compact.close_after.hide();compact.cancel.hide()
            layout.removeWidget(tool);blocked=tabs.blockSignals(True)
            try:tabs.insertTab(position,tool,title);tabs.setCurrentIndex(position)
            finally:tabs.blockSignals(blocked)
            panel._sync_method()
            tool.show()

    def _show_assembly_review(self):
        from ui.assembly_review import AssemblyReview
        from shiboken6 import isValid
        tab=self.current_tab()
        def target_current():
            return isValid(self) and isValid(tab) and self._tabs.indexOf(tab)>=0 and self.current_tab() is tab
        try:review=AssemblyReview(tab.core,self,target_current)
        except ValueError as error:
            QMessageBox.information(self,'Assembly Junction Review',str(error));return
        old=getattr(self,'_assembly_review_dialog',None)
        if old is not None:old.reject()
        self._assembly_review_dialog=review
        pending=[None]
        def clear_pending(*_):
            if pending[0] is not None and isValid(tab):
                try:tab.seq_viewer.sequence_ready.disconnect(pending[0])
                except (RuntimeError,TypeError):pass
            pending[0]=None
        def navigate(ranges):
            clear_pending()
            if not target_current() or not review.matches_current():return
            source=tab.core.sequence
            def select(sequence):
                clear_pending()
                if target_current() and sequence is tab.core.sequence and review.matches_current():
                    tab.seq_viewer.canvas()._select_parts(ranges)
                    tab.seq_viewer.canvas().scroll_to(ranges[0][0])
            tab.set_nav(NAV_SEQ)
            if tab.seq_viewer.canvas().sequence is source:select(source)
            else:
                pending[0]=select;tab.seq_viewer.sequence_ready.connect(select)
        review.position_requested.connect(navigate)
        review.finished.connect(clear_pending)
        review.finished.connect(lambda *_:setattr(self,'_assembly_review_dialog',None))
        review.finished.connect(review.deleteLater)
        review.show()

    def _toggle_display(self,key):
        tab=self.current_tab()
        preview=self._current_preview()
        if preview is not None:
            if preview.views.currentIndex()==0 and key in ('enzymes','features','primers'):
                action={'enzymes':preview.map_widget._act_enz,'features':preview.map_widget._act_feat,'primers':preview.map_widget._act_prim}[key]
            else:
                preview.views.setCurrentIndex(1);viewer=preview.viewer
                if viewer is None:return
                action={'enzymes':viewer._act_enz,'features':viewer._act_feat,'primers':viewer._act_prim,'translations':viewer._act_trans,'colors':viewer._act_colors,'alignments':viewer._act_align,'minimap':viewer._act_minimap}[key]
            action.toggle();return
        if tab.nav_index()==NAV_MAP and key in ("enzymes","features","primers"):
            action={"enzymes":tab.map._act_enz,"features":tab.map._act_feat,"primers":tab.map._act_prim}[key]
        else:
            tab.set_nav(NAV_SEQ)
            action={"enzymes":tab.seq_viewer._act_enz,"features":tab.seq_viewer._act_feat,"primers":tab.seq_viewer._act_prim,
                    "translations":tab.seq_viewer._act_trans,"colors":tab.seq_viewer._act_colors,"alignments":tab.seq_viewer._act_align,"minimap":tab.seq_viewer._act_minimap}[key]
        action.toggle()

    def _cycle_document(self,direction):
        from ui.keyboard_shortcuts import focused_context
        workflow=focused_context(self,'workflow')
        if workflow is not None:
            tabs=workflow.tabs;tabs.setCurrentIndex((tabs.currentIndex()+direction)%tabs.count());return
        if self._tabs.count():self._tabs.setCurrentIndex((self._tabs.currentIndex()+direction)%self._tabs.count())

    def _select_document(self,index):
        from ui.keyboard_shortcuts import focused_context
        workflow=focused_context(self,'workflow')
        if workflow is not None:
            if 0<=index<workflow.tabs.count():workflow.tabs.setCurrentIndex(index)
            return
        if 0<=index<self._tabs.count():self._tabs.setCurrentIndex(index)

    def _select_view(self,index):
        from ui.keyboard_shortcuts import focused_context
        preview=focused_context(self,'preview')
        if preview is not None:
            matching=next((i for i in range(preview.views.count()) if preview.views.tabText(i).split(' (',1)[0]==NAV_LABELS[index]),None)
            if matching is not None:preview.views.setCurrentIndex(matching)
            return
        self.current_tab().set_nav(index)
        if index==NAV_SEQ:self.current_viewer().canvas().setFocus()
        elif index==NAV_MAP:self.current_tab().map.canvas.setFocus()

    def _add_annotation(self,kind):
        from ui.keyboard_shortcuts import focused_context
        if focused_context(self,'preview') is not None:
            self._status.showMessage('This preview is read-only. Open the source document to add annotations.',5000);return
        if kind=='feature':self.current_tab().feature_panel._add_feature()
        else:self.current_tab().primer_panel.my_primers._add()

    def _duplicate_annotation(self,kind):
        from copy import deepcopy
        from ui.keyboard_shortcuts import focused_context
        if self.core.sequence is None:return
        if focused_context(self,'preview') is not None:
            self._status.showMessage('This preview is read-only. Open the source document to duplicate annotations.',5000);return
        tab=self.current_tab()
        original=(tab.feature_panel._selected_feature() if kind=='feature' else tab.primer_panel.my_primers._selected())
        records=self.core.sequence.features if kind=='feature' else self.core.sequence.primers
        if original is None or not any(item is original for item in records):
            self._status.showMessage(f'Select a {kind} first.',4000);return
        duplicate=deepcopy(original);duplicate.name=(original.label if kind=='feature' else original.name)+' copy'
        if kind=='feature':self.core.add_feature(duplicate)
        else:self.core.add_primer(duplicate,locate=False)

    def _cycle_view(self,direction):
        from ui.keyboard_shortcuts import focused_context
        preview=focused_context(self,'preview')
        if preview is not None:
            tabs=preview.views;tabs.setCurrentIndex((tabs.currentIndex()+direction)%tabs.count());return
        views=[NAV_MAP,NAV_SEQ,NAV_ENZ,NAV_FEAT,NAV_PRIM,NAV_HIST]
        current=self.current_tab().nav_index()
        index=views.index(current) if current in views else (-1 if direction>0 else 0)
        self.current_tab().set_nav(views[(index+direction)%len(views)])

    def _toggle_amino_codes(self):
        from ui.keyboard_shortcuts import focused_canvas
        canvas=focused_canvas(self)
        if canvas is None:return
        widget=canvas.parentWidget()
        while widget is not None:
            if isinstance(widget,SequenceViewer):widget._act_three.toggle();return
            widget=widget.parentWidget()

    def _fill_window_menu(self):
        self._window_menu.clear()
        self._window_menu.addAction(self._next_document)
        self._window_menu.addAction(self._previous_document)
        self._window_menu.addSeparator()
        for index in range(self._tabs.count()):
            tab=self._tabs.widget(index)
            action=self._window_menu.addAction(tab.title);action.setCheckable(True)
            action.setChecked(index==self._tabs.currentIndex())
            action.triggered.connect(lambda checked=False,index=index:self._tabs.setCurrentIndex(index))
        if self._protein_windows or self._rna_windows or self._alignment_windows:self._window_menu.addSeparator()
        for workspace in self._protein_windows+self._rna_windows+self._alignment_windows+list(getattr(self,'_trace_windows',[])):
            if getattr(workspace,'_closed_document',False):continue
            self._window_menu.addAction(workspace.windowTitle(),lambda checked=False,workspace=workspace:(workspace.show(),workspace.raise_(),workspace.activateWindow()))

    def _cut_selection(self):
        viewer=self.current_viewer()
        if viewer.canvas().annotation_edit_blocked():return
        interval=viewer.get_selected_range()
        if not interval:return
        from core.commands import DeleteCommand
        viewer.canvas().copy_selection();self.core.do(DeleteCommand(*interval))

    def _paste_sequence(self):
        from ui.keyboard_shortcuts import editing_command
        editing_command(self,'paste')

    def _print_view(self):
        from ui.publication_export import PublicationExportDialog
        preview=self._current_preview()
        if preview is not None:
            if preview.map.sequence is None:return
            sequence_view=preview.views.currentIndex()==1 and preview.viewer is not None
            dialog=PublicationExportDialog(preview.viewer.canvas() if sequence_view else preview.map,preview.map.sequence,self)
            if sequence_view:dialog.mode.setCurrentIndex(1)
            dialog.exec();dialog.deleteLater();return
        tab=self.current_tab()
        if tab.core.sequence is None:return
        widget=tab.map.canvas if tab.nav_index()==NAV_MAP else tab.seq_viewer.canvas() if tab.nav_index()==NAV_SEQ else tab._panels.currentWidget()
        dialog=PublicationExportDialog(widget,tab.core.sequence,self)
        if tab.nav_index()==NAV_SEQ:dialog.mode.setCurrentIndex(1)
        dialog.exec()
        dialog.deleteLater()

    def _current_preview(self):
        from ui.keyboard_shortcuts import focused_context
        preview=focused_context(self,'preview')
        if preview is None and self.current_tab().nav_index()==NAV_CLONE:
            tool=self.current_tab().cloning_panel._tabs.currentWidget();workflow=getattr(tool,'_workflow',None)
            if workflow is not None:
                index=workflow.tabs.currentIndex()
                if 0<=index<len(workflow.previews):preview=workflow.previews[index]
        return preview

    def _open_chromatogram(self, path=None):
        return self._show_trace(path=path)

    def _show_trace(self,path=None,record=None,recovered=False):
        from ui.chromatogram_dialog import ChromatogramDialog
        dialog = ChromatogramDialog(self, path=path)
        if record is not None:
            dialog.set_trace(record);dialog._states=[record];dialog._state_index=0
            if recovered:dialog._saved_trace=object();dialog.set_trace(record)
        if not hasattr(self,'_trace_windows'):self._trace_windows=[]
        self._trace_windows.append(dialog)
        dialog.saved.connect(lambda:self._forget_recovery(dialog));dialog.closing.connect(lambda:self._forget_recovery(dialog))
        dialog.changed.connect(self._refresh_modified_state)
        dialog.closing.connect(lambda:self._trace_windows.remove(dialog) if dialog in self._trace_windows else None)
        dialog.closing.connect(self._refresh_modified_state)
        dialog.open_sequence.connect(lambda sequence: self.new_tab(sequence=sequence))
        dialog.show();self._refresh_modified_state();return dialog

    def _open_msa(self):
        from ui.msa_dialog import MSADialog
        dialog=MSADialog(self);dialog.alignment_requested.connect(self._show_alignment);dialog.exec();dialog.deleteLater()

    def _open_contigs(self):
        from ui.contig_dialog import ContigDialog
        dialog=ContigDialog(self);dialog.sequence_requested.connect(lambda seq:self.new_tab(sequence=seq,description='Reviewed sequencing consensus'));dialog.alignment_requested.connect(self._show_alignment);dialog.exec();dialog.deleteLater()

    def _open_multisite(self):
        from ui.multisite_dialog import MultiSiteDialog
        dialog=MultiSiteDialog(self);dialog.product_requested.connect(lambda seq:self.new_tab(sequence=seq,description='Reviewed MultiSite LR construct'));dialog.exec();dialog.deleteLater()

    def _open_crispr(self):
        from ui.crispr_dialog import CRISPRDialog
        tab=self.current_tab();dialog=CRISPRDialog(tab.core,self)
        def navigate(parts):
            tab.set_nav(NAV_SEQ);tab.seq_viewer.canvas()._select_parts([tuple(p) for p in parts]);tab.seq_viewer.canvas().scroll_to(parts[0][0])
        dialog.position_requested.connect(navigate);dialog.exec();dialog.deleteLater()

    def _open_primer_database(self):
        import sqlite3
        if self._primer_database_dialog is not None:
            self._primer_database_dialog.show();self._primer_database_dialog.raise_();return
        from ui.primer_database_dialog import PrimerDatabaseDialog
        try:dialog=PrimerDatabaseDialog(self)
        except (ValueError,OSError,sqlite3.Error) as exc:QMessageBox.warning(self,'Primer Database',str(exc));return
        self._primer_database_dialog=dialog;dialog.finished.connect(lambda *_:setattr(self,'_primer_database_dialog',None));dialog.show()

    def _open_reviewed_records(self,records):
        if len(records)>20:raise ValueError('Open at most 20 reviewed records at once')
        for entry in records:
            if entry['kind']=='dna':self.new_tab(sequence=Sequence.from_dict(entry['record']),description='Imported reviewed sequence')
            elif entry['kind']=='protein':
                from core.protein import ProteinRecord
                self._show_protein(ProteinRecord(**entry['record']))
            elif entry['kind']=='rna':
                from core.rna import RNARecord
                self._show_rna(RNARecord.from_dict(entry['record']))

    def _import_ncbi(self):
        from ui.ncbi_import_dialog import NCBIImportDialog
        dialog=NCBIImportDialog(self);dialog.records_requested.connect(self._open_reviewed_records);dialog.exec();dialog.deleteLater()

    def _import_protein_collection(self):
        from core.protein import read_protein_collection
        from dataclasses import asdict
        path,_=QFileDialog.getOpenFileName(self,'Import protein sequences','','Protein sequences (*.faa *.fa *.fasta *.gp *.genpept *.sw *.swiss)')
        if not path:return
        try:records=read_protein_collection(path)
        except (ValueError,OSError) as exc:QMessageBox.warning(self,'Protein import',str(exc));return
        dialog=QDialog(self);dialog.setWindowTitle('Review Protein Collection');dialog.resize(800,460);layout=QVBoxLayout(dialog);layout.addWidget(QLabel('Choose up to 20 proteins to open independently. Source files are preserved.'))
        table=QTableWidget(len(records),3);table.setHorizontalHeaderLabels(['Open','Name','Length']);table.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch);layout.addWidget(table)
        for i,r in enumerate(records):
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);check.setCheckState(Qt.Checked if i<20 else Qt.Unchecked);table.setItem(i,0,check);table.setItem(i,1,QTableWidgetItem(r.name));table.setItem(i,2,QTableWidgetItem(str(len(r.sequence))))
        buttons=QDialogButtonBox(QDialogButtonBox.Open|QDialogButtonBox.Cancel);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
        if dialog.exec()==QDialog.Accepted:
            selected=[dict(kind='protein',record=asdict(r)) for i,r in enumerate(records) if table.item(i,0).checkState()==Qt.Checked]
            if len(selected)>20:QMessageBox.warning(self,'Import limit','Select at most 20 proteins');return
            self._open_reviewed_records(selected)

    def _detect_common_features(self):
        from ui.feature_library_dialog import FeatureLibraryDialog
        from core.feature_library import FeatureLibrary
        tab=self.current_tab()
        library=getattr(self,"_custom_feature_library",None)
        dialog=FeatureLibraryDialog(tab.core,library,self,auto_detect=True)
        def navigate(position):
            tab.set_nav(NAV_SEQ);tab.seq_viewer.goto(position)
        dialog.position_requested.connect(navigate)
        dialog.exec()
        self._custom_feature_library=dialog.library
        dialog.cleanup();dialog.deleteLater()

    def _review_detected_coding_order(self):
        from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
        from core.common_features import default_library
        tab=self.current_tab();library=getattr(self,'_custom_feature_library',None)
        try:dialog=DetectedFeatureRepairDialog(tab.core,library if library is not None else default_library(),self,target_current=lambda:self.current_tab() is tab)
        except ValueError as error:QMessageBox.warning(self,'Detected Coding Order',str(error));return
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _edit_chemistry(self):
        from ui.molecular_tools import ChemistryDialog
        ChemistryDialog(self.current_tab().core,self).exec()

    def _molecular_tools(self,index=0):
        from ui.molecular_tools import MolecularToolsDialog
        dialog=MolecularToolsDialog(self.current_tab().core,self,index)
        dialog.product_requested.connect(lambda product:self.new_tab(sequence=product,description="Reviewed molecular tool product proposal"))
        dialog.exec()

    def _open_coverage(self):
        from ui.coverage_dialog import CoverageDialog
        tab = self.current_tab()
        previous = getattr(tab, "_coverage_dialog", None)
        if previous is not None:
            previous.show(); previous.raise_(); previous.activateWindow()
            return
        dialog = CoverageDialog(tab.core, tab)
        tab._coverage_dialog = dialog
        dialog.setAttribute(Qt.WA_DeleteOnClose)
        dialog.finished.connect(lambda *_: setattr(tab, "_coverage_dialog", None))
        def navigate(position):
            tab.set_nav(NAV_SEQ)
            tab.seq_viewer.goto(position)
        dialog.position_requested.connect(navigate)
        def show_alignment(result):
            tab.set_nav(NAV_SEQ)
            tab.seq_viewer.set_read_alignment(result)
            dialog.hide()
        dialog.alignment_ready.connect(show_alignment)
        dialog.show()

    def _search_buffers(self):
        import uuid
        from core.project_index import compact_record
        self._buffer_targets={};overlays=[]
        targets=[(self._tabs.widget(i),'dna') for i in range(self._tabs.count())]+[(w,'protein') for w in self._protein_windows if not getattr(w,'_closed_document',False)]+[(w,'rna') for w in self._rna_windows if not getattr(w,'_closed_document',False)]
        targets += [(w,'alignment') for w in self._alignment_windows if not w._closed_document]
        for widget,kind in targets:
            record=widget.core.sequence if kind=='dna' else widget.document.record
            if record is None:continue
            if not hasattr(widget,'_search_token'):widget._search_token=uuid.uuid4().hex
            self._buffer_targets[widget._search_token]=(widget,kind)
            overlays.append(dict(token=widget._search_token,kind=kind,record=compact_record(kind,record),path=widget.core.file_path if kind=='dna' else widget.document.path))
        return overlays

    def _open_project_search(self):
        if self._project_search_dialog is not None and not getattr(self._project_search_dialog,"_closed",False):
            self._project_search_dialog.show();self._project_search_dialog.raise_();self._project_search_dialog.activateWindow();return
        from ui.project_search_dialog import ProjectSearchDialog
        dialog=ProjectSearchDialog(self._project.folder,self);self._project_search_dialog=dialog
        dialog.buffers_provider=self._search_buffers
        dialog.hit_requested.connect(self._open_project_hit)
        dialog.destroyed.connect(lambda *_:setattr(self,"_project_search_dialog",None) if self._project_search_dialog is dialog else None)
        dialog.show()

    def _open_document_overview(self):
        from ui.document_overview import DocumentOverview
        dialog=DocumentOverview(self);dialog.exec();dialog.deleteLater()

    def _open_buffer_hit(self,hit):
        from core.project_index import buffer_hash
        target=getattr(self,'_buffer_targets',{}).get(hit['buffer_token'])
        if not target:return False
        widget,kind=target
        if getattr(widget,'_closed_document',False):return False
        record=widget.core.sequence if kind=='dna' else widget.document.record
        if record is None or buffer_hash(kind,record)!=hit['signature']:
            self._status.showMessage('Open document changed since searching. Run the search again.',8000);return False
        ranges=hit['ranges']
        if kind=='dna':
            if self._tabs.indexOf(widget)<0:return False
            self._tabs.setCurrentWidget(widget)
            if ranges:
                widget.set_nav(NAV_SEQ);widget.seq_viewer.canvas()._clear_annotation_selection();widget.seq_viewer.canvas()._select_parts([tuple(p) for p in ranges]);widget.seq_viewer.canvas().scroll_to(ranges[0][0])
        elif kind=='protein':
            widget.show();widget.raise_()
            if ranges:widget._select_alignment_region(*ranges[0])
        else:
            widget.show();widget.raise_()
            if ranges:
                from PySide6.QtGui import QTextCursor
                raw=widget.text.toPlainText();positions=[i for i,c in enumerate(raw) if not c.isspace()]
                a,b=ranges[0];cursor=widget.text.textCursor();cursor.setPosition(positions[a]);cursor.setPosition(positions[b-1]+1,QTextCursor.KeepAnchor);widget.text.setTextCursor(cursor)
        return True

    def _open_project_hit(self,hit):
        if hit.get('source')=='buffer':return self._open_buffer_hit(hit)
        if hit.get('kind')=='alignment' and hit.get('path','').lower().endswith('.ggealign'):
            from core.project_search import result_is_current
            from core.alignment_io import read_alignment
            if not result_is_current(hit):return False
            try:data=read_alignment(hit['path'])
            except (ValueError,OSError) as exc:self._status.showMessage(str(exc),8000);return False
            if not result_is_current(hit):return False
            self._show_alignment(data,hit['path']);return True
        if hit.get('path','').lower().endswith('.ggecollection'):
            from core.project_search import result_is_current
            from core.collection_project import load_collection
            if not result_is_current(hit):return False
            try:
                entry=load_collection(hit['path'])['entries'][hit['record_index']]
                if not result_is_current(hit):return False
                if entry['kind']=='dna':
                    record=Sequence.from_dict(entry['record']);record._saved_provenance=entry.get('construct_history',{'nodes':[],'active':None})
                    widget=self.new_tab(sequence=record,description='Collection search result',import_primers=False)
                    if hit['ranges']:widget.set_nav(NAV_SEQ);widget.seq_viewer.canvas()._select_parts([tuple(p) for p in hit['ranges']]);widget.seq_viewer.canvas().scroll_to(hit['ranges'][0][0])
                elif entry['kind']=='protein':
                    from core.protein import ProteinRecord
                    widget=self._show_protein(ProteinRecord(**entry['record']))
                    if hit['ranges']:widget._select_alignment_region(*hit['ranges'][0])
                elif entry['kind']=='rna':
                    from core.rna import RNARecord
                    widget=self._show_rna(RNARecord.from_dict(entry['record']))
                    if hit['ranges']:
                        from PySide6.QtGui import QTextCursor
                        a,b=hit['ranges'][0];cursor=widget.text.textCursor();cursor.setPosition(a);cursor.setPosition(b,QTextCursor.KeepAnchor);widget.text.setTextCursor(cursor)
                else:
                    self._show_alignment(entry['record'])
                return True
            except (ValueError,OSError,IndexError,KeyError) as exc:self._status.showMessage(str(exc),8000);return False
        if hit.get('kind')=='rna':
            from core.project_search import result_is_current
            if not result_is_current(hit):return False
            from core.rna import load_rna
            try:record=load_rna(hit['path'])
            except (ValueError,OSError) as exc:self._status.showMessage(str(exc),8000);return False
            if not result_is_current(hit):return False
            widget=self._show_rna(record,hit['path'] if hit['path'].lower().endswith('.ggrna') else None)
            if hit['ranges']:
                from PySide6.QtGui import QTextCursor
                a,b=hit['ranges'][0];cursor=widget.text.textCursor();cursor.setPosition(a);cursor.setPosition(b,QTextCursor.KeepAnchor);widget.text.setTextCursor(cursor)
            return True
        from pathlib import Path
        from copy import deepcopy
        from core.project_search import result_is_current,_ranges
        if not result_is_current(hit):
            QMessageBox.warning(self,"Search Result Changed","The file or its primer data changed since the search. Run the search again before navigating.")
            return False
        path=hit["path"]
        if hit["kind"]=="protein":
            workspace=next((workspace for workspace in self._protein_windows if not getattr(workspace,"_closed_document",False)
                and workspace.document.path and _same_file_path(workspace.document.path,path)),None)
            if workspace is not None and workspace.document.dirty:
                workspace.show();workspace.raise_();workspace.activateWindow()
                self._status.showMessage("This protein has unsaved edits. Save and rerun project search to use current coordinates.",10000);return False
            self._open_protein(path)
            workspace=next((workspace for workspace in self._protein_windows if not getattr(workspace,"_closed_document",False)
                and workspace.document.path and _same_file_path(workspace.document.path,path)),None)
            if workspace is None:return False
            if not result_is_current(hit):
                self._status.showMessage("The protein file changed while opening. Run project search again.",10000);return False
            if hit["ranges"]:
                a,b=hit["ranges"][0];workspace._select_alignment_region(a,b)
            return True
        if hit["collection"]:
            key=(str(Path(path).resolve()),hit["record_index"],hit["signature"]["source"]["sha256"])
            tab=next((self._tabs.widget(index) for index in range(self._tabs.count()) if getattr(self._tabs.widget(index),"_project_result_key",None)==key),None)
            if tab is not None:
                self._tabs.setCurrentWidget(tab)
                if tab.core.sequence.to_dict()!=tab._project_result_snapshot:
                    self._status.showMessage("This imported record has unsaved edits. Review it before using saved-file search coordinates.",10000);return False
            else:
                from core.sequence_collection import read_collection
                try:record=read_collection(path)[hit["record_index"]]
                except (OSError,ValueError,IndexError) as error:QMessageBox.warning(self,"Open Search Result",str(error));return False
                tab=self.new_tab(sequence=record,description=f"Opened project result from {os.path.basename(path)}")
                tab._project_result_key=key;tab._project_result_snapshot=deepcopy(tab.core.sequence.to_dict())
        else:
            tab=next((self._tabs.widget(index) for index in range(self._tabs.count()) if self._tabs.widget(index).core.file_path
                and _same_file_path(self._tabs.widget(index).core.file_path,path)),None)
            if tab is not None and tab.core.dirty:
                self._tabs.setCurrentWidget(tab)
                self._status.showMessage("This DNA document has unsaved edits. Save and rerun project search to use current coordinates.",10000);return False
            self.open_path(path);tab=self.current_tab()
            if not tab.core.file_path or not _same_file_path(tab.core.file_path,path):return False
        if not result_is_current(hit):
            self._status.showMessage("The source changed while opening. Run project search again.",10000);return False
        viewer=tab.seq_viewer;canvas=viewer.canvas();ranges=[tuple(part) for part in hit["ranges"]]
        annotation=hit.get("annotation")
        if annotation and annotation[0]=="feature" and annotation[1]<len(tab.core.sequence.features):
            feature=tab.core.sequence.features[annotation[1]]
            if _ranges(feature,len(tab.core.sequence))!=hit["ranges"] or feature.label!=hit["label"]:
                self._status.showMessage("The open feature data differs from the saved search. Review the document and search again.",10000);return False
            primer=next((primer for primer in tab.core.sequence.primers if hit["mode"]=="primers" and primer.name==feature.label
                and _ranges(primer,len(tab.core.sequence))==hit["ranges"]),None)
            if primer is not None:canvas._select_primer(primer,scroll=False)
            else:canvas.select_feature(feature,scroll=False)
        elif annotation and annotation[0]=="primer" and annotation[1]<len(tab.core.sequence.primers):
            primer=tab.core.sequence.primers[annotation[1]]
            if _ranges(primer,len(tab.core.sequence))!=hit["ranges"] or primer.name!=hit["label"]:
                self._status.showMessage("The open primer data differs from the saved search. Review the document and search again.",10000);return False
            if primer.is_bound:canvas._select_primer(primer,scroll=False)
            else:
                viewer.select_range(0,0);tab.set_nav(NAV_PRIM)
                tab.primer_panel.my_primers._table.selectRow(annotation[1]);return True
        elif ranges:
            canvas._clear_annotation_selection();canvas._select_parts(ranges)
        if ranges:tab.set_nav(NAV_SEQ);canvas.scroll_to(ranges[0][0])
        return True

    def _focus_find(self):
        self._focus_find_mode('DNA')

    def _focus_find_mode(self,mode):
        from ui.keyboard_shortcuts import focused_context
        preview=focused_context(self,'preview')
        if preview is not None:preview.views.setCurrentIndex(1);viewer=preview.viewer
        else:self.current_tab().set_nav(NAV_SEQ);viewer=self.current_viewer()
        viewer._searchbar.show();viewer._search_mode.setCurrentText(mode)
        viewer._find.setFocus();viewer._find.selectAll()

    def _focus_goto(self):
        from ui.keyboard_shortcuts import focused_context
        preview=focused_context(self,'preview')
        if preview is not None:preview.views.setCurrentIndex(1);viewer=preview.viewer
        else:self.current_tab().set_nav(NAV_SEQ);viewer=self.current_viewer()
        viewer._goto.setFocus();viewer._goto.selectAll()

    def _select_range_dialog(self):
        from ui.keyboard_shortcuts import focused_context
        preview=focused_context(self,'preview')
        if preview is not None:preview.views.setCurrentIndex(1);viewer=preview.viewer
        else:self.current_tab().set_nav(NAV_SEQ);viewer=self.current_viewer()
        viewer.select_coordinates()

    def _open_example(self):
        self.open_path(os.path.join(os.path.dirname(os.path.dirname(__file__)), "examples", "pDemo.dna"))

    def _new_sequence(self):
        dialog = NewSequenceDialog(self)
        if dialog.exec() != QDialog.Accepted:
            return
        tab = self.current_tab()
        if tab.core.sequence is not None:
            tab = self.new_tab()
        tab.core.new_sequence(dialog.name.text().strip() or "Untitled", dialog.dna,
                              dialog.topology.currentText())
        tab.set_nav(NAV_SEQ)
        if not dialog.dna:
            tab.seq_viewer.toggle_edit_mode()
        self._refresh_window_state()

    def _open_file(self):
        start_dir = self._settings.value("last_dir", os.path.expanduser("~"))
        paths, _ = QFileDialog.getOpenFileNames(self, "Open Sequence File", start_dir, FILE_FILTER)
        for path in paths:
            self.open_path(path)

    def _save_collection(self):
        from dataclasses import asdict
        from core.collection_project import save_collection
        from core.workspace_state import capture_tab
        entries=[]
        for i in range(self._tabs.count()):
            tab=self._tabs.widget(i)
            if tab.core.sequence is not None:
                data=tab.core.sequence.to_dict();data['workspace']=capture_tab(tab)
                entries.append(dict(kind='dna',record=data,construct_history=tab.core.experiment_history))
        for kind,windows in (('protein',self._protein_windows),('rna',self._rna_windows)):
            for w in windows:
                if not getattr(w,'_closed_document',False):entries.append(dict(kind=kind,record=asdict(w.document.record)))
        for w in self._alignment_windows:
            if not w._closed_document:entries.append(dict(kind='alignment',record=w.snapshot()))
        if not entries:self._status.showMessage('Open documents before saving a collection.',5000);return
        path,_=QFileDialog.getSaveFileName(self,'Save document collection','project.ggecollection','Govinde collection (*.ggecollection)')
        if path:
            try:save_collection(path,entries);self._status.showMessage('Saved portable collection; original document save states are unchanged.',7000)
            except (ValueError,OSError) as exc:QMessageBox.warning(self,'Cannot save collection',str(exc))

    def _open_collection(self,path=None):
        from core.collection_project import load_collection
        if not path:path,_=QFileDialog.getOpenFileName(self,'Open document collection','','Govinde collection (*.ggecollection)')
        if not path:return
        try:data=load_collection(path)
        except (ValueError,OSError,TypeError,KeyError) as exc:QMessageBox.warning(self,'Cannot open collection',str(exc));return
        dialog=QDialog(self);dialog.setWindowTitle('Review Collection Documents');dialog.resize(750,450);layout=QVBoxLayout(dialog)
        layout.addWidget(QLabel('Choose up to 20 documents to open as independent unsaved copies.'))
        table=QTableWidget(len(data['entries']),3);table.setHorizontalHeaderLabels(['Open','Name','Type']);table.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch);layout.addWidget(table)
        for i,entry in enumerate(data['entries']):
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);check.setCheckState(Qt.Checked if i<20 else Qt.Unchecked);table.setItem(i,0,check)
            table.setItem(i,1,QTableWidgetItem(entry['record'].get('name','Alignment')));table.setItem(i,2,QTableWidgetItem(entry['kind']))
        buttons=QDialogButtonBox(QDialogButtonBox.Open|QDialogButtonBox.Cancel);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
        if dialog.exec()!=QDialog.Accepted:return
        selected=[entry for i,entry in enumerate(data['entries']) if table.item(i,0).checkState()==Qt.Checked]
        if len(selected)>20:QMessageBox.warning(self,'Collection limit','Select at most 20 documents at once.');return
        for entry in selected:
            if entry['kind']=='dna':
                record=Sequence.from_dict(entry['record']);record._saved_provenance=entry.get('construct_history',{'nodes':[],'active':None})
                self.new_tab(sequence=record,description='Imported from saved collection',import_primers=False)
            elif entry['kind']=='protein':
                from core.protein import ProteinRecord
                self._show_protein(ProteinRecord(**entry['record']))
            elif entry['kind']=='rna':
                from core.rna import RNARecord
                self._show_rna(RNARecord.from_dict(entry['record']))
            else:
                self._show_alignment(entry['record'])

    def _import_collection(self):
        from core.sequence_collection import read_collection
        from ui.collection_import_dialog import CollectionImportDialog
        path,_=QFileDialog.getOpenFileName(self,"Import Multiple Sequences","",
            "Sequence collections (*.fasta *.fa *.fna *.gb *.gbk *.genbank *.gbff);;All files (*)")
        if not path:return
        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            sequences=read_collection(path)
        except (OSError,ValueError,TypeError) as error:
            QMessageBox.warning(self,"Import Multiple Sequences",str(error));return
        finally:QApplication.restoreOverrideCursor()
        dialog=CollectionImportDialog(sequences,self)
        if dialog.exec()!=QDialog.Accepted:
            dialog.deleteLater();return
        selected=dialog.selected_sequences()
        dialog.deleteLater()
        progress=QProgressDialog("Opening selected DNA records…","Stop",0,len(selected),self)
        progress.setWindowTitle("Import Multiple Sequences");progress.setMinimumDuration(500)
        progress.setWindowModality(Qt.WindowModal)
        opened=0
        for index,sequence in enumerate(selected):
            progress.setValue(index);QApplication.processEvents()
            if progress.wasCanceled():break
            self.new_tab(sequence=sequence,description=f"Imported record from {os.path.basename(path)}")
            opened+=1
        progress.close();progress.deleteLater()
        self._status.showMessage(f"Imported {opened} of {len(selected)} selected records as separate documents",6000)

    def _show_protein(self,record,path=None):
        from core.protein import ProteinDocument
        from ui.protein_workspace import ProteinWorkspace
        workspace=ProteinWorkspace(ProteinDocument(record,path),self)
        self._protein_windows.append(workspace)
        workspace.saved.connect(lambda:self._forget_recovery(workspace))
        workspace.closing.connect(lambda:self._forget_recovery(workspace))
        workspace.closing.connect(self._refresh_modified_state)
        workspace.changed.connect(self._refresh_modified_state)
        workspace.destroyed.connect(lambda *_:self._protein_windows.remove(workspace) if workspace in self._protein_windows else None)
        workspace.show();self._refresh_modified_state();return workspace

    def _show_rna(self,record,path=None):
        from ui.rna_workspace import RNAWorkspace
        workspace=RNAWorkspace(record,self,path);self._rna_windows.append(workspace)
        workspace.dna_requested.connect(lambda s:self.new_tab(sequence=s,description='Explicit RNA to DNA sequence conversion'))
        workspace.protein_requested.connect(self._show_protein)
        workspace.saved.connect(lambda:self._forget_recovery(workspace));workspace.closing.connect(lambda:self._forget_recovery(workspace))
        workspace.changed.connect(self._refresh_modified_state);workspace.show();self._refresh_modified_state();return workspace

    def _show_alignment(self,data,path=None):
        from ui.alignment_workspace import AlignmentWorkspace
        workspace=AlignmentWorkspace(data,self,path);self._alignment_windows.append(workspace)
        workspace.saved.connect(lambda:self._forget_recovery(workspace));workspace.closing.connect(lambda:self._forget_recovery(workspace))
        workspace.closing.connect(self._refresh_modified_state);workspace.changed.connect(self._refresh_modified_state)
        workspace.show();self._refresh_modified_state();return workspace

    def _new_rna(self):
        from core.rna import RNARecord
        self._show_rna(RNARecord(name='New RNA',sequence='A'))

    def _transcribe_rna(self):
        from core.rna import RNARecord
        source=self.current_viewer().get_selected_text() or self.core.seq_str
        if source:self._show_rna(RNARecord(name=self.core.display_name+'_RNA',sequence=source.replace('T','U'),notes='Explicit DNA sequence transcription; cellular transcription is not simulated.'))

    def _forget_recovery(self,widget):
        if self._recovery is not None:self._recovery.forget(widget)

    def enable_recovery(self,root=None,review=True):
        if self._recovery is not None:return self._recovery
        from ui.recovery_manager import RecoveryManager
        try:self._recovery=RecoveryManager(self,root)
        except OSError as error:
            self._status.showMessage(f"Automatic recovery is unavailable: {error}",15000);return None
        if review:QTimer.singleShot(0,lambda:self._recovery.review(automatic=True))
        return self._recovery

    def _review_recovery(self):
        manager=self._recovery or self.enable_recovery(review=False)
        if manager is not None:manager.review()

    def _new_protein(self):
        from ui.protein_workspace import ProteinEditDialog
        dialog=ProteinEditDialog(parent=self)
        if dialog.exec()==QDialog.Accepted:self._show_protein(dialog.record)
        dialog.deleteLater()

    def _open_protein(self,path=None):
        from core.protein import read_protein
        if not path:
            path,_=QFileDialog.getOpenFileName(self,"Open Protein","","Protein documents (*.ggp *.faa *.fasta *.fa);;All files (*)")
        if not path:return
        for workspace in self._protein_windows:
            if getattr(workspace,"_closed_document",False):continue
            if workspace.document.path and os.path.abspath(workspace.document.path)==os.path.abspath(path):
                workspace.show();workspace.raise_();workspace.activateWindow();return
        try:record=read_protein(path)
        except (OSError,ValueError) as error:
            QMessageBox.warning(self,"Open Protein",str(error));return
        self._show_protein(record,path)

    def _make_protein(self):
        from core.protein import ProteinRecord
        from ui.protein_workspace import ProteinEditDialog,TranslationDialog
        canvas=self.current_viewer().canvas();source=canvas.sequence
        if source is None:return
        ranges=canvas.selected_ranges()
        origin=f"Translated from {source.name}. Reference regions (1-based): "+", ".join(f"{a+1}–{b}" for a,b in ranges)
        peptide=canvas.selected_protein()
        if not peptide and canvas._active_feature is not None:
            feature=canvas._active_feature
            records,_,_=canvas._protein_records(("cds",id(feature)))
            peptide="".join(record[1] for record in records)
        if peptide:
            try:record=ProteinRecord(name=source.name+"_protein",sequence=peptide,
                origin=origin+"\nCopied from the displayed translation, honoring its feature/frame options.")
            except ValueError as error:QMessageBox.warning(self,"Make Protein",str(error));return
            dialog=ProteinEditDialog(record,self)
        else:
            dna=canvas.selected_text()
            if not dna:
                self._status.showMessage("Select amino acids, a translated feature, or DNA first",5000);return
            dialog=TranslationDialog(dna,source.name,origin,canvas._genetic_code,self)
        if dialog.exec()==QDialog.Accepted:self._show_protein(dialog.record)
        dialog.deleteLater()

    def open_path(self, path: str):
        from pathlib import Path
        suffix=Path(path).suffix.lower()
        if suffix in ('.ggrna','.frn'):
            from core.rna import load_rna
            try:self._show_rna(load_rna(path),path if suffix=='.ggrna' else None)
            except (ValueError,OSError) as exc:QMessageBox.warning(self,'Cannot open RNA',str(exc))
            return
        if suffix in ('.ggealign','.aln','.sto','.phy','.nex','.afa'):
            from core.alignment_io import read_alignment
            try:
                self._show_alignment(read_alignment(path),path if suffix=='.ggealign' else None)
            except (ValueError,OSError) as exc:
                recovered=None
                if suffix=='.ggealign':
                    from core.alignment_io import recover_alignment_metadata
                    try:recovered=recover_alignment_metadata(path)
                    except (ValueError,OSError):pass
                if recovered is not None:
                    choice=QMessageBox.question(self,'Review Alignment Metadata','The sequences are readable, but optional evidence cannot be verified:\n\n'+str(exc)+'\n\nOpen a separate unsaved copy? Unverified metadata will be preserved as text without assigning quality scores or source coordinates. The source file is preserved.',QMessageBox.Yes|QMessageBox.No,QMessageBox.No)
                    if choice==QMessageBox.Yes:self._show_alignment(recovered)
                else:QMessageBox.warning(self,'Cannot open alignment',str(exc))
            return
        if suffix=='.ggecollection':self._open_collection(path);return
        if path and os.path.splitext(path)[1].lower() in (".ggp",".faa",'.gp','.genpept','.sw','.swiss'):
            self._open_protein(path);return
        if path and os.path.splitext(path)[1].lower() in (".ab1", ".abi",'.scf','.ggetrace'):
            self._open_chromatogram(path)
            return
        if not path or not os.path.isfile(path):
            return
        # reuse the current tab if it is empty
        tab = self.current_tab()
        if tab.core.sequence is not None:
            for i in range(self._tabs.count()):
                t = self._tabs.widget(i)
                if t.core.file_path and os.path.abspath(t.core.file_path) == os.path.abspath(path):
                    self._tabs.setCurrentIndex(i)
                    return
            tab = self.new_tab()
        try:
            QApplication.setOverrideCursor(Qt.WaitCursor)
            tab.core.load_file(path)
            if os.path.splitext(path)[1].lower() in (".dna",".gb",".gbk",".genbank",".gbff",'.embl','.fastq','.fq'):
                tab._protected_source_path=os.path.abspath(path)
        except Exception as e:
            QMessageBox.critical(self, "Open", f"Failed to load file:\n{e}")
            return
        finally:
            QApplication.restoreOverrideCursor()
        self._settings.setValue("last_dir", os.path.dirname(path))
        self._add_recent(path)
        self._update_tab_title(tab)
        self._status.showMessage(f"Opened {path}"+(" — imported original protected; Save As creates an edited copy" if getattr(tab,"_protected_source_path",None) else ""),8000)

    def _save(self, tab: _FileTab) -> bool:
        if tab.core.sequence is None:
            return False
        path = tab.core.file_path
        protected=getattr(tab,"_protected_source_path",None)
        if protected and path and _same_file_path(path,protected):
            return self._save_as(tab)
        if not path or os.path.splitext(path)[1].lower() not in (".gge", ".dna", ".gb", ".gbk", ".genbank", ".gbff", ".fasta", ".fa", ".fna", ".seq", ".txt"):
            return self._save_as(tab)
        try:
            tab.core.save(path)
        except Exception as e:
            QMessageBox.critical(self, "Save", str(e))
            return False
        self._status.showMessage(f"Saved {path}", 4000)
        self._update_tab_title(tab)
        return True

    def _save_as(self, tab: _FileTab) -> bool:
        if tab.core.sequence is None:
            return False
        base = tab.core.file_path or os.path.join(self._settings.value("last_dir", os.path.expanduser("~")),
                                                   f"{tab.core.display_name}.gge")
        protected=getattr(tab,"_protected_source_path",None)
        if protected and _same_file_path(base,protected):
            base=os.path.splitext(base)[0]+"_edited.gge"
        path, selected_filter = QFileDialog.getSaveFileName(self, "Save As", base, SAVE_FILTER)
        if not path:
            return False
        if not os.path.splitext(path)[1]:
            path += {"DNA document (*.dna)": ".dna", "GenBank (*.gb *.gbk)": ".gb", "FASTA (*.fasta *.fa)": ".fasta"}.get(selected_filter, ".gge")
        if self._is_protected_source(tab,path):return False
        try:
            tab.core.save(path)
        except Exception as e:
            QMessageBox.critical(self, "Save", str(e))
            return False
        self._settings.setValue("last_dir", os.path.dirname(path))
        self._add_recent(path)
        self._update_tab_title(tab)
        self._status.showMessage(f"Saved {path}", 4000)
        return True

    def _is_protected_source(self,tab,path):
        source=getattr(tab,"_protected_source_path",None)
        if source and _same_file_path(path,source):
            QMessageBox.warning(self,"Preserve Imported Original",
                "This app does not preserve every SnapGene/GenBank field. Choose a new filename to keep the imported original intact. "
                "Use .gge for the supported document data, or export a separate .dna/GenBank copy.")
            return True
        return False

    def _export_map(self):
        from ui.publication_export import PublicationExportDialog
        from ui.map_widget import MapCanvas
        tab=self.current_tab()
        preview=self._current_preview();source=preview.map.sequence if preview is not None else tab.core.sequence
        if source is None:return
        canvas=MapCanvas();canvas.resize(1100,850);canvas.set_sequence(source)
        canvas.set_enzyme_sites(preview.map._enzyme_sites if preview is not None else tab.restriction_panel.current_sites())
        dialog=PublicationExportDialog(canvas,source,self)
        try:dialog.exec()
        finally:dialog.deleteLater();canvas.close();canvas.deleteLater()

    def _export(self, fmt: str):
        tab = self.current_tab()
        if tab.core.sequence is None:
            return
        filt = {"gb": "GenBank (*.gb)", "fasta": "FASTA (*.fasta)", "dna": "DNA document (*.dna)",'embl':'EMBL (*.embl)','fastq':'FASTQ (*.fastq)'}[fmt]
        path, _ = QFileDialog.getSaveFileName(self, "Export", f"{tab.core.display_name}.{fmt}", filt)
        if not path:
            return
        if self._is_protected_source(tab,path):return
        try:
            if fmt in ('embl','fastq'):tab.core.export_additional(path,fmt)
            else:{"gb": tab.core.save_genbank, "fasta": tab.core.save_fasta, "dna": tab.core.save_dna}[fmt](path)
            self._status.showMessage(f"Exported {path}", 4000)
            if fmt=='dna' and tab.core.sequence.file_metadata.get('snapgene_original'):
                from core.compatibility import unchanged_snapgene
                if unchanged_snapgene(tab.core.sequence) is None:self._status.showMessage('Exported supported edited DNA data; opaque source packets remain archived in .gge and were not copied with stale coordinates.',12000)
        except Exception as e:
            QMessageBox.critical(self, "Export", str(e))

    # recent files ------------------------------------------------------
    def _recent(self) -> list[str]:
        v = self._settings.value("recent", [])
        return [p for p in (v if isinstance(v, list) else [v]) if p]

    def _add_recent(self, path: str):
        rec = [p for p in self._recent() if p != path]
        rec.insert(0, path)
        self._settings.setValue("recent", rec[:10])
        self._rebuild_recent()

    def _rebuild_recent(self):
        self._recent_menu.clear()
        for p in self._recent():
            a = self._recent_menu.addAction(os.path.basename(p))
            a.setToolTip(p)
            a.triggered.connect(lambda _=False, p=p: self.open_path(p))
        if not self._recent():
            self._recent_menu.addAction("(empty)").setEnabled(False)

    # ------------------------------------------------------------------ #
    # Edit helpers
    # ------------------------------------------------------------------ #
    def _toggle_edit_mode(self):
        v = self.current_viewer()
        if self._current_preview() is not None:
            self._status.showMessage('Cloning previews are read-only. Open the source document to edit its bases.',6000)
            for action in (self._edit_act,self._tb_edit):
                action.blockSignals(True);action.setChecked(v.is_edit_mode());action.blockSignals(False)
            return
        v.toggle_edit_mode()
        on = v.is_edit_mode()
        for a in (self._edit_act, self._tb_edit):
            a.blockSignals(True); a.setChecked(on); a.blockSignals(False)
        if on and self.current_tab().nav_index() == NAV_MAP:
            self.current_tab().set_nav(NAV_SEQ)

    def _insert_dialog(self):
        if self._current_preview() is not None:
            self._status.showMessage('Cloning previews are read-only. Open the source document to insert or replace bases.',6000);return
        tab = self.current_tab()
        if tab.core.sequence is None:
            return
        tab.set_nav(NAV_SEQ)
        tab.seq_viewer.review_bases()

    def _focus_sequence_region(self):
        preview=self._current_preview()
        if preview is not None:
            preview.views.setCurrentIndex(1)
            if preview.viewer is not None:preview.viewer.focus_region()
            return
        tab=self.current_tab();tab.set_nav(NAV_SEQ);tab.seq_viewer.focus_region()

    def _extract_selected_dna(self):
        from core.sequence_extract import extract_selection
        tab=self.current_tab();source=tab.core.sequence
        ranges=tab.seq_viewer.get_selected_ranges()
        if source is None or not ranges:
            self._status.showMessage("Select DNA, a feature, or codons first",4000);return
        count=sum(b-a for a,b in ranges)
        name,ok=QInputDialog.getText(self,"Make DNA from Selection",
            f"Create a linear document with {count:,} selected bases in selection order.\nComplete features and binding sites are retained; partial annotations are omitted.\nName:",
            text=f"{source.name}_selection")
        if not ok:return
        try:product=extract_selection(source,ranges,name.strip())
        except ValueError as error:
            QMessageBox.warning(self,"Make DNA from Selection",str(error));return
        self.new_tab(sequence=product,description=f"Extracted selected DNA from {source.name}")

    def _orient_document(self,operation):
        from ui.sequence_orientation_dialog import SequenceOrientationDialog
        source=self.core.sequence
        if source is None or not len(source):
            self._status.showMessage("Open a nonempty DNA document first",4000);return
        if operation=="rotate_origin" and not source.is_circular:
            self._status.showMessage("Changing the sequence start requires circular DNA",5000);return
        from copy import deepcopy
        snapshot=deepcopy(source.to_dict())
        dialog=SequenceOrientationDialog(source,operation,min(self.current_viewer().caret(),len(source)-1),self)
        if dialog.exec()==QDialog.Accepted:
            if self.core.sequence is not source or source.to_dict()!=snapshot:
                QMessageBox.warning(self,"Document Changed","The document changed while the preview was open. Open the preview again.")
            else:
                try:
                    changed=self.core.orient_sequence(operation,dialog.origin.value()-1)
                    self._status.showMessage("DNA orientation updated. Undo is available." if changed else "No document change was needed.",5000)
                except ValueError as error:QMessageBox.warning(self,"Sequence Orientation",str(error))
        dialog.deleteLater()

    def _revcomp_selection(self):
        tab = self.current_tab()
        rng = tab.seq_viewer.get_selected_range()
        if not rng or not tab.core.sequence:
            self._status.showMessage("Select a region first", 3000)
            return
        from core.commands import ReplaceCommand
        from core.sequence import COMPLEMENT
        s, e = rng
        sub = tab.core.sequence.seq[s:e]
        tab.core.do(ReplaceCommand(s, e, sub.translate(COMPLEMENT)[::-1]))
        tab.seq_viewer.select_range(s, e)

    def _find_orfs(self):
        tab = self.current_tab()
        tab.set_nav(NAV_SMART)
        tab.smart_panel.orf._find()

    # ------------------------------------------------------------------ #
    def _show_shortcuts(self):
        from ui.keyboard_shortcuts import KeyboardShortcutsDialog
        self._fill_window_menu()
        dialog=KeyboardShortcutsDialog(self)
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _show_about(self):
        from core.release import VERSION
        QMessageBox.about(self, f"About {APP_NAME}",
                          f"<b>{APP_NAME}</b><br>Version {VERSION} — Preview<br>An independent DNA/protein workbench.<br><br>"
                          "Circular / linear maps • editable sequence view with undo • 220+ restriction enzymes • "
                          "gel simulation • primers & PCR • Gibson / restriction / TA / Golden Gate cloning • "
                          "ORF finder, GC plot, codon optimisation • compatible .dna file import/export.<br><br>Govinde Gene Editor is independent and is not affiliated with or endorsed by SnapGene or Dotmatics.<br><br>"
                          "Built with Python, PySide6 and Biopython.<br>See Help → Capabilities and Known Limitations before evaluating this preview.")

    def _show_capabilities(self):
        from core.release import VERSION,CAPABILITIES
        dialog=QDialog(self);dialog.setWindowTitle(f"Capabilities and Limitations — {VERSION}");dialog.resize(820,580)
        layout=QVBoxLayout(dialog);text=QPlainTextEdit();text.setReadOnly(True);text.setPlainText(CAPABILITIES)
        layout.addWidget(text);close=QPushButton("Close");close.clicked.connect(dialog.accept);layout.addWidget(close)
        dialog.exec();dialog.deleteLater()

    def _copy_support_information(self):
        import json
        from core.release import support_information
        QApplication.clipboard().setText(json.dumps(support_information(),indent=2))
        self._status.showMessage("Support information copied to clipboard",4000)

    # ------------------------------------------------------------------ #
    # Drag & drop, geometry, close
    # ------------------------------------------------------------------ #
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        for url in e.mimeData().urls():
            self.open_path(url.toLocalFile())

    def _restore_geometry(self):
        g = self._settings.value("geometry")
        if g:
            self.restoreGeometry(g)
        from ui.window_geometry import fit_to_screen
        fit_to_screen(self)

    def closeEvent(self, e: QCloseEvent):
        for workspace in list(self._protein_windows)+list(self._rna_windows)+list(self._alignment_windows)+list(getattr(self,'_trace_windows',[])):
            if not workspace.maybe_save():e.ignore();return
        for i in range(self._tabs.count()):
            t: _FileTab = self._tabs.widget(i)
            if t.core.dirty:
                self._tabs.setCurrentIndex(i)
                r = QMessageBox.question(self, "Unsaved changes",
                                         f"“{t.core.display_name}” has unsaved changes. Save before quitting?",
                                         QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel)
                if r == QMessageBox.Cancel:
                    e.ignore()
                    return
                if r == QMessageBox.Save and not self._save(t):
                    e.ignore()
                    return
        self._settings.setValue("geometry", self.saveGeometry())
        for workspace in list(self._protein_windows)+list(self._rna_windows)+list(self._alignment_windows)+list(getattr(self,'_trace_windows',[])):
            workspace._close_approved=True;workspace.close()
        if self._recovery is not None:
            try:self._recovery.finish()
            except OSError:pass  # Retaining a copy is safer than blocking a confirmed shutdown.
        e.accept()
