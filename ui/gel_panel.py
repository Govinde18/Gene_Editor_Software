"""Gel simulation panel: agarose gel with glowing bands, ladder, enzyme picker."""

from __future__ import annotations
import math

from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QLineEdit, QComboBox,
    QListWidget, QListWidgetItem, QPushButton, QTableWidget, QTableWidgetItem,
    QHeaderView, QAbstractItemView, QSplitter, QCheckBox, QSizePolicy,
    QToolButton, QFileDialog, QTabWidget,
)
from PySide6.QtCore import Qt, Signal, QRectF, QPointF, QTimer
from PySide6.QtGui import (
    QPainter, QColor, QPen, QBrush, QLinearGradient, QRadialGradient, QFont,
    QFontMetrics, QPixmap,
)

import ui.theme as theme
from restriction.digest import RestrictionDigestEngine
from restriction.enzyme_db import ENZYME_DB, COMMON_ENZYMES


LADDERS = {
    "1 kb": [10000, 8000, 6000, 5000, 4000, 3000, 2500, 2000, 1500, 1000, 750, 500, 250],
    "1 kb Plus": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 700, 500, 400, 300, 200, 100],
    "100 bp": [1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
    "λ HindIII": [23130, 9416, 6557, 4361, 2322, 2027, 564, 125],
    "50 bp steps (generic)": list(range(1000,49,-50)),
    "λ EcoRI": [21226,7421,5804,5643,4878,3530],
    "NEB 1 kb Plus (N3200)": [10000,8000,6000,5000,4000,3000,2000,1500,1000,700,500,400,300,200,100],
    "Custom": [10000,3000,1000,500,100],
}
# Bands that are brighter in commercial ladders (reference bands)
LADDER_BRIGHT = {"1 kb": {3000, 1000}, "1 kb Plus": {1500, 500}, "100 bp": {500}}


class GelCanvas(QWidget):
    """Dark agarose gel with glowing blue-white bands (log-scale migration)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.ladder_name = "1 kb"
        self.lanes: list[tuple[str, list[int]]] = []   # (label, [fragment sizes])
        self.show_labels = True
        self.agarose = 1.0      # % agarose (affects separation range)
        self.calibration=None
        self.custom_ladder=None
        self.setMinimumSize(300, 380)
        self.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)

    def set_lanes(self, lanes: list[tuple[str, list[int]]]):
        self.lanes = lanes
        self.update()

    # migration model ---------------------------------------------------
    def _range(self):
        lad = self.ladder_sizes()
        all_sizes = lad
        hi = max(all_sizes + [1000])
        lo = min(all_sizes + [10000])
        hi = max(hi * 1.15, lad[0] * 1.05)
        lo = min(lo * 0.8, lad[-1] * 0.9)
        return max(lo, 20), hi

    def _y(self, bp: int, top: float, height: float) -> float:
        if self.calibration:
            from core.gel_calibration import migration_mm
            distance=migration_mm(bp,self.calibration)
            return top-1000 if distance is None else top+height*distance/self.calibration['conditions']['gel_length_mm']
        from core.gel_simulation import estimated_migration_mm, DEFAULT_CONDITIONS
        conditions=dict(DEFAULT_CONDITIONS,agarose_percent=self.agarose)
        return top + height * estimated_migration_mm(bp,conditions)/conditions['gel_length_mm']

    def ladder_sizes(self):return self.custom_ladder if self.custom_ladder else LADDERS[self.ladder_name]

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()

        # Gel plate background with subtle vignette
        grad = QLinearGradient(0, 0, 0, h)
        grad.setColorAt(0, QColor("#141a24"))
        grad.setColorAt(1, QColor("#0b0f16"))
        p.fillRect(self.rect(), QBrush(grad))

        top, bottom = 48, h - 26
        gel_h = bottom - top
        lanes = [("Ladder", self.ladder_sizes())] + self.lanes
        n = len(lanes)
        left, right = 56, w - 16
        lane_pitch = (right - left) / max(n, 1)
        lane_w = min(64, lane_pitch * 0.62)

        # wells
        for i in range(n):
            cx = left + lane_pitch * (i + 0.5)
            p.setPen(QPen(QColor("#2b3442"), 1))
            p.setBrush(QBrush(QColor("#0a0d12")))
            p.drawRoundedRect(QRectF(cx - lane_w / 2, top - 14, lane_w, 8), 2, 2)

        # ladder size labels on the left
        lad = self.ladder_sizes()
        p.setFont(theme.mono_font(7))
        fm = QFontMetrics(p.font())
        p.setPen(QColor("#8fa3bf"))
        for bp in lad:
            y = self._y(bp, top, gel_h)
            if not top<=y<=bottom:continue
            txt = f"{bp / 1000:g} kb" if bp >= 1000 else f"{bp} bp"
            p.drawText(QPointF(4, y + fm.ascent() / 2 - 1), txt)
            p.setPen(QPen(QColor("#2b3442"), 1))
            p.drawLine(QPointF(left - 14, y), QPointF(left - 4, y))
            p.setPen(QColor("#8fa3bf"))

        # bands
        for i, (label, sizes) in enumerate(lanes):
            cx = left + lane_pitch * (i + 0.5)
            is_ladder = i == 0
            bright = LADDER_BRIGHT.get(self.ladder_name, set()) if is_ladder else set()
            total = sum(sizes) or 1
            counts: dict[int, int] = {}
            for s in sizes:
                counts[s] = counts.get(s, 0) + 1
            for size, cnt in counts.items():
                if size <= 0:
                    continue
                y = self._y(size, top, gel_h)
                if not top<=y<=bottom:continue
                # Intensity ~ mass (size × copies); ladders are normalised
                if is_ladder:
                    inten = 0.55 + (0.45 if size in bright else 0.0)
                else:
                    inten = 0.35 + 0.65 * min(1.0, (size * cnt / total) * 2.2)
                # band thickness: smaller fragments diffuse slightly more
                thick = 3.0 + 2.0 * (1 - min(1, math.log10(max(size, 10)) / 4.3))
                self._draw_band(p, cx, y, lane_w, thick, inten, cnt)

            # lane label
            p.setFont(theme.ui_font(8))
            fm2 = QFontMetrics(p.font())
            p.setPen(QColor("#c9d4e3"))
            txt = fm2.elidedText(label, Qt.ElideRight, int(lane_pitch - 4))
            p.drawText(QRectF(cx - lane_pitch / 2, top - 44, lane_pitch, 26),
                       Qt.AlignHCenter | Qt.AlignBottom | Qt.TextWordWrap, txt)

            # fragment size labels beside bands (sample lanes only)
            if self.show_labels and not is_ladder:
                p.setFont(theme.mono_font(7))
                fm3 = QFontMetrics(p.font())
                beside = lane_pitch - lane_w > 44
                last_y = -1e9
                for size in sorted(counts, reverse=True):
                    y = self._y(size, top, gel_h)
                    if not top<=y<=bottom:continue
                    lbl = f"{size:,}"
                    if counts[size] > 1:
                        lbl += f"×{counts[size]}"
                    p.setPen(QColor("#9fd3ff"))
                    if beside:
                        if y - last_y < fm3.height() - 1:
                            y = last_y + fm3.height() - 1
                        last_y = y
                        p.drawText(QPointF(cx + lane_w / 2 + 3, y + fm3.ascent() / 2 - 1), lbl)
                    else:
                        ty = y - 5
                        if ty - last_y < fm3.height():
                            ty = last_y + fm3.height()
                        last_y = ty
                        p.drawText(QPointF(cx - fm3.horizontalAdvance(lbl) / 2, ty), lbl)

        # frame
        p.setPen(QPen(QColor("#2b3442"), 1))
        p.setBrush(Qt.NoBrush)
        p.drawRect(QRectF(left - 18, top - 18, right - left + 24, gel_h + 30))
        p.setPen(QColor("#556477"))
        p.setFont(theme.ui_font(7))
        p.drawText(QRectF(0, h - 18, w, 16), Qt.AlignCenter,
                   (f"Measured calibration · {self.calibration['conditions']['agarose_percent']:g}% agarose · no extrapolation" if self.calibration else "Estimated linear dsDNA · 5 V/cm · 60 min · 80 mm"))

    def _draw_band(self, p: QPainter, cx: float, y: float, lane_w: float,
                   thick: float, inten: float, cnt: int):
        inten = max(0.15, min(1.0, inten))
        # glow halo
        glow = QRadialGradient(QPointF(cx, y), lane_w * 0.75)
        c0 = QColor(120, 190, 255, int(150 * inten))
        c1 = QColor(120, 190, 255, 0)
        glow.setColorAt(0.0, c0)
        glow.setColorAt(1.0, c1)
        p.setPen(Qt.NoPen)
        p.setBrush(QBrush(glow))
        p.drawEllipse(QPointF(cx, y), lane_w * 0.75, thick * 2.4 + 4)
        # band body
        body = QLinearGradient(cx - lane_w / 2, y, cx + lane_w / 2, y)
        edge = QColor(150, 205, 255, int(90 * inten))
        core = QColor(235, 247, 255, int(255 * inten))
        body.setColorAt(0.0, edge)
        body.setColorAt(0.5, core)
        body.setColorAt(1.0, edge)
        p.setBrush(QBrush(body))
        p.drawRoundedRect(QRectF(cx - lane_w / 2, y - thick / 2, lane_w, thick), thick / 2, thick / 2)

    def render_pixmap(self) -> QPixmap:
        pm = QPixmap(self.size())
        self.render(pm)
        return pm


class GelPanel(QWidget):
    """Digest picker + gel image + fragment table."""

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self.engine = RestrictionDigestEngine(core_engine)
        self._counts: dict[str, int] = {}
        self._build_ui()
        core_engine.subscribe("sequence_loaded", lambda s: self._on_sequence())
        core_engine.subscribe("sequence_edited", lambda s, c=None: self._schedule())
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(300)
        self._timer.timeout.connect(self._on_sequence)
        # Keep batch digest comparison available without making users leave the
        # source-aware lane workflow. Construct the heavier preview on first use.
        old_layout=self.layout();legacy=QWidget();legacy.setLayout(old_layout)
        outer=QVBoxLayout(self);outer.setContentsMargins(0,0,0,0)
        self.workspaces=QTabWidget();self.workspaces.setDocumentMode(True)
        self._workspace_page=QWidget();self._workspace_layout=QVBoxLayout(self._workspace_page);self._workspace_layout.setContentsMargins(0,0,0,0)
        self.workspaces.addTab(self._workspace_page,'Gel Simulation');self.workspaces.addTab(legacy,'Digest Comparison');outer.addWidget(self.workspaces)
        self.workspace=None

    def showEvent(self,event):
        super().showEvent(event)
        if self.workspace is None:
            from ui.gel_workspace import GelWorkspace
            self.workspace=GelWorkspace(self.core,self);self._workspace_layout.addWidget(self.workspace)

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        split = QSplitter(Qt.Horizontal)

        # ---- left: picker
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.setSpacing(4)
        self._search = QLineEdit()
        self._search.setPlaceholderText("Search enzymes…")
        self._search.textChanged.connect(self._filter)
        ll.addWidget(self._search)
        self._list = QListWidget()
        self._list.setUniformItemSizes(True)
        self._list.setMaximumWidth(160)
        self._list.itemChanged.connect(lambda _: self._run())
        ll.addWidget(self._list, 1)
        self._quick = QLineEdit()
        self._quick.setPlaceholderText("or type: EcoRI, BamHI")
        self._quick.setToolTip("Comma-separated enzyme names; press Enter to select them")
        self._quick.returnPressed.connect(self._apply_quick)
        ll.addWidget(self._quick)
        qrow = QHBoxLayout()
        b_clear = QPushButton("Clear")
        b_clear.clicked.connect(self._clear)
        b_unique = QPushButton("Unique 6+")
        b_unique.setToolTip("Select all unique 6+ cutters")
        b_unique.clicked.connect(self._select_unique)
        qrow.addWidget(b_clear); qrow.addWidget(b_unique)
        ll.addLayout(qrow)
        split.addWidget(left)

        # ---- right: gel + options
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.setSpacing(4)
        opts = QHBoxLayout()
        opts.setSpacing(4)
        self._ladder = QComboBox()
        self._ladder.addItems(list(LADDERS.keys()))
        self._ladder.setToolTip("DNA ladder")
        for cb in (self._ladder,):
            cb.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self._ladder.currentTextChanged.connect(self._run)
        opts.addWidget(self._ladder)
        self._agarose = QComboBox()
        self._agarose.addItems(["0.7 %", "1.0 %", "1.5 %", "2.0 %"])
        self._agarose.setCurrentIndex(1)
        self._agarose.setToolTip("Gel percentage (affects separation range)")
        self._agarose.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self._agarose.currentTextChanged.connect(self._run)
        opts.addWidget(self._agarose)
        self._mode = QComboBox()
        self._mode.addItems(["Each + all", "All only", "Each"])
        self._mode.setToolTip("Which lanes to show: one per enzyme, the combined digest, or both")
        self._mode.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self._mode.currentTextChanged.connect(self._run)
        opts.addWidget(self._mode)
        self._lbl_chk = QCheckBox("Sizes")
        self._lbl_chk.setToolTip("Show fragment sizes beside bands")
        self._lbl_chk.setChecked(True)
        self._lbl_chk.toggled.connect(self._run)
        opts.addWidget(self._lbl_chk)
        opts.addStretch()
        b_save = QToolButton()
        b_save.setText("PNG…")
        b_save.setToolTip("Save gel image")
        b_save.clicked.connect(self._save_png)
        opts.addWidget(b_save)
        workbench=QToolButton();workbench.setText('Gel Workbench…');workbench.clicked.connect(self._open_workbench);opts.addWidget(workbench)
        rl.addLayout(opts)

        self._gel = GelCanvas()
        rl.addWidget(self._gel, 1)

        self._table = QTableWidget(0, 5)
        self._table.setHorizontalHeaderLabels(["Lane", "Fragment", "Size (bp)", "Range", "Ends"])
        hh = self._table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(3, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(4, QHeaderView.Stretch)
        self._table.verticalHeader().setVisible(False)
        self._table.verticalHeader().setDefaultSectionSize(20)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setMaximumHeight(170)
        self._table.setAlternatingRowColors(True)
        rl.addWidget(self._table)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        split.setSizes([150, 540])
        layout.addWidget(split, 1)

        self._info = QLabel("Pick one or more enzymes to simulate a digest.")
        self._info.setProperty("role", "dim")
        self._info.setWordWrap(True)
        layout.addWidget(self._info)

        self._populate_list()

    # ------------------------------------------------------------------ #
    def _populate_list(self):
        self._list.blockSignals(True)
        self._list.setUpdatesEnabled(False)
        self._list.clear()
        names = sorted(ENZYME_DB, key=lambda n: (n not in COMMON_ENZYMES, n.lower()))
        for n in names:
            it = QListWidgetItem(n)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable)
            it.setCheckState(Qt.Unchecked)
            self._list.addItem(it)
        self._list.blockSignals(False)
        self._list.setUpdatesEnabled(True)
        self._update_counts()

    def _update_counts(self):
        self._counts = self.engine.all_site_counts() if self.core.seq_str else {}
        blocked=self._list.blockSignals(True)
        self._list.setUpdatesEnabled(False)
        try:
            for i in range(self._list.count()):
                it = self._list.item(i)
                n = it.text().split(" ")[0]
                c = self._counts.get(n, 0)
                it.setText(f"{n}  ({c})" if self.core.seq_str else n)
                it.setForeground(QColor(theme.c("text") if c else theme.c("text_dim")))
        finally:
            self._list.blockSignals(blocked)
            self._list.setUpdatesEnabled(True)

    def _schedule(self):
        self._timer.start()

    def _on_sequence(self):
        self._update_counts()
        self._run()

    def _filter(self, text: str):
        t = text.strip().lower()
        for i in range(self._list.count()):
            it = self._list.item(i)
            it.setHidden(bool(t) and t not in it.text().lower())

    def _selected(self) -> list[str]:
        out = []
        for i in range(self._list.count()):
            it = self._list.item(i)
            if it.checkState() == Qt.Checked:
                out.append(it.text().split(" ")[0])
        return out

    def _set_checked(self, names: set[str]):
        self._list.blockSignals(True)
        for i in range(self._list.count()):
            it = self._list.item(i)
            n = it.text().split(" ")[0]
            it.setCheckState(Qt.Checked if n in names else Qt.Unchecked)
        self._list.blockSignals(False)
        self._run()

    def _apply_quick(self):
        names = {x.strip() for x in self._quick.text().replace(";", ",").split(",") if x.strip()}
        lookup = {k.lower(): k for k in ENZYME_DB}
        resolved = {lookup[n.lower()] for n in names if n.lower() in lookup}
        self._set_checked(resolved | set(self._selected()))

    def _clear(self):
        self._set_checked(set())

    def _select_unique(self):
        if not self.core.seq_str:
            return
        self._set_checked(set(self.engine.find_unique_cutters(6)))

    def select_enzymes(self, names: list[str]):
        self._set_checked(set(names))
        if self.workspace is not None and self.workspace.selected>=0:
            lane=self.workspace.lane_settings[self.workspace.selected]
            lane.update(mode='digest',enzymes=names[:4]);self.workspace.select_lane(self.workspace.selected);self.workspace.schedule()

    # ------------------------------------------------------------------ #
    def _run(self):
        enzymes = self._selected()
        self._gel.ladder_name = self._ladder.currentText()
        self._gel.agarose = float(self._agarose.currentText().split("%")[0])
        self._gel.show_labels = self._lbl_chk.isChecked()
        self._table.setRowCount(0)
        if not enzymes or not self.core.seq_str:
            circular=bool(self.core.sequence is not None and self.core.sequence.is_circular)
            self._gel.set_lanes([("Uncut linear", [self.core.seq_len])] if self.core.seq_len and not circular else [])
            self._info.setText("Pick enzymes to simulate a digest. Uncut circular migration requires topology-specific measurements." if circular else "Pick one or more enzymes to simulate a digest.")
            return

        mode = self._mode.currentIndex()      # 0 each+combined, 1 combined only, 2 each
        lanes: list[tuple[str, list[int]]] = []
        results = []
        if mode != 1:
            for e in enzymes:
                r = self.engine.digest([e])
                results.append((e, r))
        if (mode == 0 and len(enzymes) > 1) or mode == 1:
            r = self.engine.digest(enzymes)
            results.append((" + ".join(enzymes), r))

        for label, r in results:
            lanes.append((label, r.fragment_sizes))
            for i, f in enumerate(sorted(r.fragments, key=lambda x: -x.size)):
                row = self._table.rowCount()
                self._table.insertRow(row)
                self._table.setItem(row, 0, QTableWidgetItem(label))
                self._table.setItem(row, 1, QTableWidgetItem(str(i + 1)))
                sz = QTableWidgetItem(f"{f.size:,}")
                sz.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self._table.setItem(row, 2, sz)
                self._table.setItem(row, 3, QTableWidgetItem(f"{f.start + 1:,}–{f.end:,}"))
                ends = f"{f.left_enzyme or '—'} ({f.left_type}) … {f.right_enzyme or '—'} ({f.right_type})"
                self._table.setItem(row, 4, QTableWidgetItem(ends))
        self._gel.set_lanes(lanes)
        summary = "; ".join(f"{lbl}: {len(r.fragments)} fragment{'s' if len(r.fragments) != 1 else ''}"
                            for lbl, r in results)
        self._info.setText(summary)

    def _save_png(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save gel image", "gel.png", "PNG image (*.png)")
        if path:
            self._gel.render_pixmap().save(path, "PNG")

    def _open_workbench(self):
        from ui.gel_workbench import GelWorkbench
        GelWorkbench(self._gel.lanes,self).exec()
