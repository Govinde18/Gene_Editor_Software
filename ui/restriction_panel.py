"""Enzymes panel: enzyme list with per-row checkboxes, set filter, map toggles."""

from __future__ import annotations
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QComboBox,
    QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView,
    QPushButton, QCheckBox, QMenu,QInputDialog,QFileDialog,QMessageBox,
)
from PySide6.QtCore import Qt, Signal, QTimer
from PySide6.QtGui import QColor

import ui.theme as theme
from restriction.digest import RestrictionDigestEngine, find_sites, CutSite
from restriction.enzyme_db import ENZYME_DB, ENZYME_SETS, COMMON_ENZYMES


# Names of the enzyme sets in the order shown in the filter menus
SET_NAMES = [
    "Unique 6+ cutters",
    "Unique cutters",
    "Unique & dual cutters",
    "6+ cutters",
    "8+ cutters",
    "Common cloning enzymes",
    "Non-cutters",
    "Blunt cutters",
    "5' overhang",
    "3' overhang",
    "Type IIS",
    "All enzymes",
    "All Commercial",
    "Nonredundant Commercial",
    "New England Biolabs",
    "Thermo Fisher Scientific",
    "Golden Gate Enzymes",
]


class RestrictionPanel(QWidget):
    sites_changed = Signal(list)         # list[CutSite] currently shown on the map
    site_activated = Signal(int)         # bp position to jump to
    set_changed = Signal(str)            # enzyme set name

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self.engine = RestrictionDigestEngine(core_engine)
        self._counts: dict[str, int] = {}
        self._sites: dict[str, list[CutSite]] = {}
        self._checked: set[str] = set()
        self._set_name = "Unique 6+ cutters"
        self._custom_sets={}
        from PySide6.QtCore import QSettings
        import json
        try:
            values=json.loads(QSettings("Govinde","GeneEditor").value("custom_enzyme_sets","{}"))
            from restriction.custom_sets import validate_set
            if isinstance(values,dict) and len(values)<=100:
                for label,names in values.items():
                    label,names=validate_set(label,names)
                    if label not in SET_NAMES:self._custom_sets[label]=names
        except (ValueError,TypeError):self._custom_sets={}
        from restriction.enzyme_db import commercial_enzymes,nonredundant_enzymes
        self._commercial=commercial_enzymes()
        self._nonredundant=nonredundant_enzymes(self._commercial)
        from Bio import Restriction
        self._supplier_sets={label:{name for name in ENZYME_DB if code in getattr(getattr(Restriction,name,None),"suppl",())}
            for label,code in (("New England Biolabs","N"),("Thermo Fisher Scientific","B"))}
        self._debounce = QTimer(self)
        self._debounce.setSingleShot(True)
        self._debounce.setInterval(250)
        self._debounce.timeout.connect(self._recompute)
        self._build_ui()
        theme.subscribe(self.refresh_palette)
        core_engine.subscribe("sequence_loaded", self._on_loaded)
        core_engine.subscribe("sequence_edited", self._on_edited)

    # ------------------------------------------------------------------ #
    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        top = QHBoxLayout()
        self._search = QLineEdit()
        self._search.setPlaceholderText("Search enzyme or site (e.g. EcoRI, GAATTC)")
        self._search.textChanged.connect(self._populate)
        top.addWidget(self._search, stretch=1)
        self._set_combo = QComboBox()
        self._set_combo.addItems(SET_NAMES)
        self._set_combo.addItems(sorted(self._custom_sets))
        self._set_combo.currentTextChanged.connect(self._on_set_changed)
        top.addWidget(self._set_combo)
        layout.addLayout(top)
        sets=QPushButton("Manage Custom Enzyme Sets…");sets.clicked.connect(self._manage_sets)
        layout.addWidget(sets)

        btns = QHBoxLayout()
        self._btn_sel = QPushButton("Show Selected on Map")
        self._btn_sel.setProperty("primary", "true")
        self._btn_sel.clicked.connect(self._emit_sites)
        self._btn_all = QPushButton("Show All")
        self._btn_all.setToolTip("Check every enzyme in the current list")
        self._btn_all.clicked.connect(self._check_all)
        self._btn_none = QPushButton("Hide All")
        self._btn_none.clicked.connect(self._check_none)
        btns.addWidget(self._btn_sel)
        btns.addWidget(self._btn_all)
        btns.addWidget(self._btn_none)
        layout.addLayout(btns)

        self._table = QTableWidget(0, 6)
        self._table.setHorizontalHeaderLabels(["", "Enzyme", "Site", "Cuts", "Positions", "End"])
        hh = self._table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.Fixed)
        hh.setSectionResizeMode(1, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(3, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(4, QHeaderView.Stretch)
        hh.setSectionResizeMode(5, QHeaderView.ResizeToContents)
        self._table.setColumnWidth(0, 26)
        self._table.verticalHeader().setVisible(False)
        self._table.verticalHeader().setDefaultSectionSize(22)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setSelectionMode(QAbstractItemView.SingleSelection)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.itemChanged.connect(self._on_item_changed)
        self._table.cellClicked.connect(self._on_cell_clicked)
        self._table.cellDoubleClicked.connect(self._on_cell_double_clicked)
        self._table.setSortingEnabled(True)
        layout.addWidget(self._table, stretch=1)

        self._info = QLabel("")
        self._info.setProperty("role", "dim")
        self._info.setWordWrap(True)
        layout.addWidget(self._info)

    # ------------------------------------------------------------------ #
    # Enzyme sets
    # ------------------------------------------------------------------ #
    def set_names(self) -> list[str]:
        return SET_NAMES+sorted(self._custom_sets)+([self._document_set_name] if hasattr(self,'_document_set_name') else [])

    def restore_display_choice(self,state):
        name=state['set']
        if name not in SET_NAMES and name not in self._custom_sets:
            self._document_set_name='Saved Document Selection';self._document_set_members=set(state['checked'])
            name=self._document_set_name
            if self._set_combo.findText(name)<0:self._set_combo.addItem(name)
        self.select_set(name)
        self._checked=set(state['checked'])&set(ENZYME_DB);self._populate();self._emit_sites()
        return sorted(set(state['checked'])-set(ENZYME_DB))

    def current_set(self) -> str:
        return self._set_name

    def select_set(self, name: str):
        if name in self.set_names():
            self._set_combo.setCurrentText(name)

    def build_set_menu(self, parent=None) -> QMenu:
        menu = QMenu(parent)
        for name in self.set_names():
            act = menu.addAction(name)
            act.setCheckable(True)
            act.setChecked(name == self._set_name)
            act.triggered.connect(lambda _=False, n=name: self.select_set(n))
        return menu

    def _in_set(self, name: str) -> bool:
        e = ENZYME_DB[name]
        c = self._counts.get(name, 0)
        s = self._set_name
        if s==getattr(self,'_document_set_name',None):return name in self._document_set_members
        if s in self._custom_sets:return name in self._custom_sets[s]
        if s == "All Commercial":return name in self._commercial
        if s == "Nonredundant Commercial":return name in self._nonredundant
        if s in self._supplier_sets:return name in self._supplier_sets[s]
        if s == "Golden Gate Enzymes":return name in {"BsaI","BsmBI","BbsI","SapI"}
        if s == "Unique 6+ cutters":
            return c == 1 and e["site_len"] >= 6
        if s == "Unique cutters":
            return c == 1
        if s == "Unique & dual cutters":
            return 1 <= c <= 2
        if s == "6+ cutters":
            return e["site_len"] >= 6 and c > 0
        if s == "8+ cutters":
            return e["site_len"] >= 8 and c > 0
        if s == "Common cloning enzymes":
            return name in COMMON_ENZYMES
        if s == "Non-cutters":
            return c == 0
        if s == "Blunt cutters":
            return e["overhang"] == "blunt" and c > 0
        if s == "5' overhang":
            return e["overhang"] == "5'" and c > 0
        if s == "3' overhang":
            return e["overhang"] == "3'" and c > 0
        if s == "Type IIS":
            return e["type"] == "IIS"
        return True

    def _manage_sets(self):
        menu=QMenu(self)
        menu.addAction("Save checked enzymes as a set…",self._save_checked_set)
        menu.addAction("Import enzyme set…",self._import_set)
        menu.addAction("Export current set…",self._export_set)
        menu.exec(self.mapToGlobal(self.rect().center()))

    def _remember_set(self,name,names):
        import json
        from PySide6.QtCore import QSettings
        from restriction.custom_sets import validate_set
        name,names=validate_set(name,names)
        if name in SET_NAMES:raise ValueError("Choose a name different from a built-in set")
        if len(self._custom_sets)>=100 and name not in self._custom_sets:raise ValueError("Limit custom enzyme sets to 100")
        self._custom_sets[name]=names
        QSettings("Govinde","GeneEditor").setValue("custom_enzyme_sets",json.dumps(self._custom_sets))
        if self._set_combo.findText(name)<0:self._set_combo.addItem(name)
        self.select_set(name)

    def _save_checked_set(self):
        name,ok=QInputDialog.getText(self,"Custom enzyme set","Set name:")
        if ok:
            try:self._remember_set(name,sorted(self._checked))
            except ValueError as exc:QMessageBox.warning(self,"Cannot save set",str(exc))

    def _import_set(self):
        from restriction.custom_sets import load_set
        path,_=QFileDialog.getOpenFileName(self,"Import enzyme set","","Enzyme set (*.json)")
        if path:
            try:self._remember_set(*load_set(path))
            except (ValueError,OSError) as exc:QMessageBox.warning(self,"Cannot import set",str(exc))

    def _export_set(self):
        from restriction.custom_sets import save_set
        path,_=QFileDialog.getSaveFileName(self,"Export enzyme set","enzymes.json","Enzyme set (*.json)")
        if path:
            try:save_set(path,self._set_name,[n for n in ENZYME_DB if self._in_set(n)])
            except (ValueError,OSError) as exc:QMessageBox.warning(self,"Cannot export set",str(exc))

    def _on_set_changed(self, name: str):
        self._set_name = name
        # A new set replaces the map selection by default (SnapGene behaviour)
        self._checked = {n for n in ENZYME_DB if self._in_set(n) and self._counts.get(n, 0) > 0}
        if name == "All enzymes":
            self._checked = set()
        self._populate()
        self._emit_sites()
        self.set_changed.emit(name)

    # ------------------------------------------------------------------ #
    # Computation
    # ------------------------------------------------------------------ #
    def _on_loaded(self, seq):
        self._recompute()
        self._checked = {n for n in ENZYME_DB if self._in_set(n) and self._counts.get(n, 0) > 0}
        self._populate()
        self._emit_sites()

    def _on_edited(self, seq, cmd=None):
        self._debounce.start()

    def _recompute(self):
        self._sites = {}
        self._counts = {}
        seq = self.core.seq_str
        circ = self.core.sequence.is_circular if self.core.sequence else False
        if seq and self.core.sequence.file_metadata.get('strandedness')!='single':
            for name in ENZYME_DB:
                s = find_sites(seq, name, circ,getattr(self.core.sequence,"chemistry",None))
                self._sites[name] = s
                self._counts[name] = len(s)
        if self.sender() is self._debounce:
            self._populate()
            self._emit_sites()

    def refresh(self):
        self._recompute()
        self._populate()
        self._emit_sites()

    # ------------------------------------------------------------------ #
    def refresh_palette(self):
        """Recolor existing rows without resetting their identity or view position."""
        blocked=self._table.blockSignals(True)
        try:
            for row in range(self._table.rowCount()):
                item=self._table.item(row,1);count=self._table.item(row,3)
                if item is not None:item.setForeground(QColor(theme.c('enzyme') if count is not None and count.data(Qt.DisplayRole)==1 else theme.c('text')))
        finally:self._table.blockSignals(blocked)

    def _populate(self):
        query = self._search.text().strip().upper()
        self._table.blockSignals(True)
        self._table.setSortingEnabled(False)
        self._table.setRowCount(0)
        shown = 0
        for name in sorted(ENZYME_DB, key=str.lower):
            e = ENZYME_DB[name]
            if not self._in_set(name):
                continue
            if query and query not in name.upper() and query not in e["pattern"]:
                continue
            c = self._counts.get(name, 0)
            r = self._table.rowCount()
            self._table.insertRow(r)
            chk = QTableWidgetItem()
            chk.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            chk.setCheckState(Qt.Checked if name in self._checked else Qt.Unchecked)
            chk.setData(Qt.UserRole, name)
            self._table.setItem(r, 0, chk)
            it_name = QTableWidgetItem(name)
            from core.chemistry import enzyme_details,site_status
            it_name.setToolTip(enzyme_details(name)+"\nCurrent molecule: "+site_status(name,self.core.sequence.chemistry if self.core.sequence else {})[1])
            it_name.setForeground(QColor(theme.c("enzyme")) if c == 1 else QColor(theme.c("text")))
            self._table.setItem(r, 1, it_name)
            self._table.setItem(r, 2, QTableWidgetItem(e["notation"]))
            it_c = QTableWidgetItem()
            it_c.setData(Qt.DisplayRole, c)
            it_c.setTextAlignment(Qt.AlignCenter)
            self._table.setItem(r, 3, it_c)
            sites = self._sites.get(name, [])
            pos_txt = ", ".join(f"{s.cut_top + 1:,}" for s in sites[:8]) + (" …" if len(sites) > 8 else "")
            self._table.setItem(r, 4, QTableWidgetItem(pos_txt))
            self._table.setItem(r, 5, QTableWidgetItem(e["overhang"]))
            shown += 1
        self._table.setSortingEnabled(True)
        self._table.blockSignals(False)
        n_checked = len([n for n in self._checked if self._counts.get(n, 0)])
        self._info.setText(f"{shown} enzymes in “{self._set_name}”  •  {n_checked} shown on map")

    def _on_item_changed(self, item: QTableWidgetItem):
        if item.column() != 0:
            return
        name = item.data(Qt.UserRole)
        if item.checkState() == Qt.Checked:
            self._checked.add(name)
        else:
            self._checked.discard(name)
        self._emit_sites()

    def _on_cell_clicked(self, row: int, col: int):
        if col == 0:
            return
        name = self._table.item(row, 0).data(Qt.UserRole)
        sites = self._sites.get(name, [])
        if sites:
            self.site_activated.emit(sites[0].cut_top)

    def _on_cell_double_clicked(self, row: int, col: int):
        name = self._table.item(row, 0).data(Qt.UserRole)
        if name in self._checked:
            self._checked.discard(name)
        else:
            self._checked.add(name)
        self._table.blockSignals(True)
        self._table.item(row, 0).setCheckState(Qt.Checked if name in self._checked else Qt.Unchecked)
        self._table.blockSignals(False)
        self._emit_sites()

    def _check_all(self):
        for r in range(self._table.rowCount()):
            self._checked.add(self._table.item(r, 0).data(Qt.UserRole))
        self._populate()
        self._emit_sites()

    def _check_none(self):
        self._checked.clear()
        self._populate()
        self._emit_sites()

    def _emit_sites(self):
        sites: list[CutSite] = []
        for name in self._checked:
            sites.extend(self._sites.get(name, []))
        sites.sort(key=lambda s: s.cut_top)
        self._info.setText(self._info.text().split("  •")[0] +
                           f"  •  {len(self._checked)} enzymes / {len(sites)} sites on map")
        self.sites_changed.emit(sites)

    # ------------------------------------------------------------------ #
    def checked_enzymes(self) -> list[str]:
        return sorted(self._checked)

    def current_sites(self) -> list[CutSite]:
        sites = []
        for name in self._checked:
            sites.extend(self._sites.get(name, []))
        return sorted(sites, key=lambda s: s.cut_top)

    def counts(self) -> dict[str, int]:
        return dict(self._counts)
