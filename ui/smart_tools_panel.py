"""Smart Tools panel: ORF finder, GC% plot, reverse complement, codon optimisation."""

from __future__ import annotations
import math

from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QGroupBox, QPushButton,
    QLabel, QTextEdit, QSpinBox, QTabWidget, QTableWidget, QTableWidgetItem,
    QHeaderView, QComboBox, QCheckBox, QAbstractItemView, QApplication, QSlider,
)
from PySide6.QtCore import Qt, Signal, QRectF, QPointF
from PySide6.QtGui import QPainter, QColor, QPen, QFontMetrics, QPainterPath, QBrush

import ui.theme as theme
from core.features import Feature
from core.sequence import clean_sequence, COMPLEMENT
from smart_tools.orf_finder import ORFFinder, translate
from smart_tools.translator import Translator
from smart_tools.gc_content import GCContent
from smart_tools.codon_optimizer import CodonOptimizer, back_translate, ECOLI_CODON_USAGE
from primer_design.tm_calculator import gc_content


def _duplex_tm(seq: str) -> float:
    n = max(1, len(seq))
    return 81.5 + 16.6 * math.log10(0.05) + 0.41 * gc_content(seq) - 675.0 / n


# ====================================================================== #
class ORFTab(QWidget):
    region_selected = Signal(int, int)

    def __init__(self, core, parent=None):
        super().__init__(parent)
        self.core = core
        self._orfs = []
        layout = QVBoxLayout(self)
        form = QHBoxLayout()
        form.addWidget(QLabel("Min length:"))
        self._min_len = QSpinBox(); self._min_len.setRange(30, 10000); self._min_len.setValue(100); self._min_len.setSuffix(" bp")
        form.addWidget(self._min_len)
        self._atg_only = QCheckBox("ATG start only"); self._atg_only.setChecked(True)
        form.addWidget(self._atg_only)
        from smart_tools.genetic_code import available_genetic_codes
        self._code=QComboBox();self._code.setMaximumWidth(250)
        for table_id,name in available_genetic_codes():self._code.addItem(f"{table_id}. {name}",table_id)
        form.addWidget(self._code)
        btn = QPushButton("Find ORFs (6 frames)"); btn.setProperty("primary", "true")
        btn.clicked.connect(self._find)
        form.addWidget(btn)
        form.addStretch()
        layout.addLayout(form)

        self._table = QTableWidget(0, 8)
        self._table.setHorizontalHeaderLabels(["Start", "Stop", "Strand", "Frame", "Length", "aa", "Tm", "Protein"])
        hh = self._table.horizontalHeader()
        for c in range(7):
            hh.setSectionResizeMode(c, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(7, QHeaderView.Stretch)
        self._table.verticalHeader().setVisible(False)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setAlternatingRowColors(True)
        self._table.setSortingEnabled(True)
        self._table.cellClicked.connect(self._on_click)
        layout.addWidget(self._table, 1)

        row = QHBoxLayout()
        b_feat = QPushButton("Add selected ORF as CDS feature")
        b_feat.clicked.connect(self._add_feature)
        b_all = QPushButton("Add all as features")
        b_all.clicked.connect(self._add_all)
        b_prot = QPushButton("Copy protein")
        b_prot.clicked.connect(self._copy_protein)
        row.addWidget(b_feat); row.addWidget(b_all); row.addWidget(b_prot); row.addStretch()
        layout.addLayout(row)
        self._info = QLabel(""); self._info.setProperty("role", "dim")
        layout.addWidget(self._info)
        self._code.currentIndexChanged.connect(self._invalidate)
        self._atg_only.toggled.connect(self._invalidate);self._min_len.valueChanged.connect(self._invalidate)
        core.subscribe("sequence_loaded",self._invalidate);core.subscribe("sequence_edited",self._invalidate)

    def _invalidate(self,*_):
        self._orfs=[];self._table.setRowCount(0);self._info.setText("Inputs changed. Find ORFs again.")

    def _find(self):
        if not self.core.sequence:
            return
        finder = ORFFinder(min_length=self._min_len.value(),table_id=self._code.currentData(),alternative_starts=not self._atg_only.isChecked())
        seq = self.core.seq_str
        n = len(seq)
        orfs = finder.find_orfs(seq, self.core.sequence.is_circular)
        self._orfs = [(o.start,o.end,o.strand,o.frame,o.length,o.protein) for o in orfs]
        self._table.setSortingEnabled(False)
        self._table.setRowCount(0)
        for start, end, strand, frame, length, prot in self._orfs:
            r = self._table.rowCount()
            self._table.insertRow(r)
            sub = (seq+seq)[start:end]
            if strand==-1:sub=sub.translate(COMPLEMENT)[::-1]
            vals = [start + 1, end, "+" if strand == 1 else "−", f"{'+' if strand == 1 else '−'}{frame}",
                    length, len(prot), round(_duplex_tm(sub), 1)]
            for c, v in enumerate(vals):
                it = QTableWidgetItem()
                it.setData(Qt.DisplayRole, v)
                if c in (0, 1, 4, 5, 6):
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self._table.setItem(r, c, it)
            it = QTableWidgetItem(prot[:40] + ("…" if len(prot) > 40 else ""))
            it.setFont(theme.mono_font(9))
            it.setData(Qt.UserRole, r)
            self._table.setItem(r, 7, it)
        self._table.setSortingEnabled(True)
        self._info.setText(f"{len(self._orfs)} ORFs ≥ {self._min_len.value()} bp in 6 frames")

    def _current(self):
        row = self._table.currentRow()
        if row < 0:
            return None
        idx = self._table.item(row, 7).data(Qt.UserRole)
        return self._orfs[idx] if idx is not None and idx < len(self._orfs) else None

    def _on_click(self, row, col):
        o = self._current()
        if o:
            self.region_selected.emit(o[0], min(o[1],self.core.seq_len))

    def _orf_feature(self,orf):
        start,end,strand,frame,length,protein=orf
        parts=[]
        if end>self.core.seq_len:
            parts=[[start,self.core.seq_len],[0,end-self.core.seq_len]]
            if strand==-1:parts.reverse()
            start,end=0,self.core.seq_len
        return Feature(name=f"ORF_{orf[0]+1}",type="CDS",start=start,end=end,strand=strand,parts=parts,
                       qualifiers={"transl_table":str(self._code.currentData())},notes=f"{len(protein)} aa, frame {frame}; genetic code {self._code.currentData()}")

    def _add_feature(self):
        selected=self._current()
        if selected:self.core.add_feature(self._orf_feature(selected))

    def _add_all(self):
        self.core.add_features([self._orf_feature(orf) for orf in self._orfs])

    def _copy_protein(self):
        o = self._current()
        if o:
            QApplication.clipboard().setText(o[5])


# ====================================================================== #
class GCPlotWidget(QWidget):
    position_clicked = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self._data: list[tuple[int, float]] = []
        self._skew: list[tuple[int, float]] = []
        self._seq_len = 0
        self._hover_x = None
        self.setMinimumHeight(200)
        self.setMouseTracking(True)
        theme.subscribe(self.update)

    def set_data(self, data, skew, seq_len):
        self._data, self._skew, self._seq_len = data, skew, seq_len
        self.update()

    def _plot_rect(self) -> QRectF:
        return QRectF(44, 18, self.width() - 60, self.height() - 44)

    def paintEvent(self, event):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), QColor(theme.c("surface")))
        text = QColor(theme.c("text")); dim = QColor(theme.c("text_dim"))
        if not self._data:
            p.setPen(dim)
            p.drawText(self.rect(), Qt.AlignCenter, "Click “Calculate” to plot GC% across the sequence")
            return
        r = self._plot_rect()
        p.setPen(QPen(QColor(theme.c("border")), 1))
        p.drawRect(r)
        max_pos = max(1, self._seq_len)

        def x(pos): return r.left() + pos / max_pos * r.width()
        def y_gc(v): return r.bottom() - v / 100 * r.height()

        # grid
        p.setFont(theme.ui_font(7))
        for v in (25, 50, 75):
            p.setPen(QPen(QColor(theme.c("border")), 1, Qt.DashLine))
            p.drawLine(QPointF(r.left(), y_gc(v)), QPointF(r.right(), y_gc(v)))
            p.setPen(dim)
            p.drawText(QPointF(4, y_gc(v) + 3), f"{v}%")
        p.setPen(dim)
        p.drawText(QPointF(4, r.top() + 3), "100%")
        p.drawText(QPointF(4, r.bottom() + 3), "0%")
        # x ticks
        step = 10 ** max(0, int(math.log10(max_pos)) - 1)
        while max_pos / step > 12:
            step *= 2
        pos = 0
        while pos <= max_pos:
            p.setPen(QPen(QColor(theme.c("border")), 1))
            p.drawLine(QPointF(x(pos), r.bottom()), QPointF(x(pos), r.bottom() + 4))
            p.setPen(dim)
            lbl = f"{pos / 1000:g}k" if pos >= 1000 else str(pos)
            p.drawText(QPointF(x(pos) - 8, r.bottom() + 15), lbl)
            pos += step

        # GC fill + line
        path = QPainterPath()
        path.moveTo(x(self._data[0][0]), r.bottom())
        for pos_, v in self._data:
            path.lineTo(x(pos_), y_gc(v))
        path.lineTo(x(self._data[-1][0]), r.bottom())
        path.closeSubpath()
        fill = QColor(theme.c("accent")); fill.setAlpha(50)
        p.fillPath(path, fill)
        line = QPainterPath()
        for i, (pos_, v) in enumerate(self._data):
            (line.moveTo if i == 0 else line.lineTo)(x(pos_), y_gc(v))
        p.setPen(QPen(QColor(theme.c("accent")), 1.5))
        p.drawPath(line)

        # skew (scaled to ±1 across plot height, drawn in enzyme colour)
        if self._skew:
            sk = QPainterPath()
            for i, (pos_, v) in enumerate(self._skew):
                yy = r.center().y() - v * r.height() / 2
                (sk.moveTo if i == 0 else sk.lineTo)(x(pos_), yy)
            p.setPen(QPen(QColor(theme.c("warning")), 1, Qt.DotLine))
            p.drawPath(sk)

        # mean line
        mean = sum(v for _, v in self._data) / len(self._data)
        p.setPen(QPen(QColor(theme.c("success")), 1))
        p.drawLine(QPointF(r.left(), y_gc(mean)), QPointF(r.right(), y_gc(mean)))
        p.setPen(text)
        p.setFont(theme.ui_font(8))
        p.drawText(QPointF(r.right() - 150, r.top() + 12), f"GC% (blue)  skew (amber)  mean {mean:.1f}%")

        # hover crosshair
        if self._hover_x is not None and r.left() <= self._hover_x <= r.right():
            pos_ = int((self._hover_x - r.left()) / r.width() * max_pos)
            nearest = min(self._data, key=lambda d: abs(d[0] - pos_))
            p.setPen(QPen(dim, 1, Qt.DashLine))
            p.drawLine(QPointF(self._hover_x, r.top()), QPointF(self._hover_x, r.bottom()))
            p.setPen(text)
            p.drawText(QPointF(min(self._hover_x + 6, r.right() - 90), r.top() + 26), f"{nearest[0]:,} bp: {nearest[1]:.1f}%")

    def mouseMoveEvent(self, e):
        self._hover_x = e.position().x()
        self.update()

    def leaveEvent(self, e):
        self._hover_x = None
        self.update()

    def mousePressEvent(self, e):
        r = self._plot_rect()
        if self._seq_len and r.left() <= e.position().x() <= r.right():
            self.position_clicked.emit(int((e.position().x() - r.left()) / r.width() * self._seq_len))


class GCTab(QWidget):
    position_clicked = Signal(int)

    def __init__(self, core, parent=None):
        super().__init__(parent)
        self.core = core
        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Window:"))
        self._window = QSpinBox(); self._window.setRange(10, 10000); self._window.setValue(100); self._window.setSuffix(" bp")
        row.addWidget(self._window)
        row.addWidget(QLabel("Step:"))
        self._step = QSpinBox(); self._step.setRange(1, 1000); self._step.setValue(10)
        row.addWidget(self._step)
        btn = QPushButton("Calculate"); btn.setProperty("primary", "true"); btn.clicked.connect(self._calc)
        row.addWidget(btn)
        row.addStretch()
        layout.addLayout(row)
        self._plot = GCPlotWidget()
        self._plot.position_clicked.connect(self.position_clicked)
        layout.addWidget(self._plot, 1)
        self._info = QLabel(""); self._info.setProperty("role", "dim")
        layout.addWidget(self._info)

    def _calc(self):
        if not self.core.sequence:
            return
        seq = self.core.seq_str
        w = min(self._window.value(), max(10, len(seq)))
        step = max(1, min(self._step.value(), w))
        # auto-coarsen the step for huge sequences
        if len(seq) / step > 20000:
            step = max(step, len(seq) // 20000)
        tool = GCContent()
        data = tool.windowed_gc(seq, w, step)
        skew = tool.skew(seq, w, step)
        self._plot.set_data(data, skew, len(seq))
        if data:
            vals = [v for _, v in data]
            lo = min(data, key=lambda d: d[1]); hi = max(data, key=lambda d: d[1])
            self._info.setText(f"Global GC {tool.global_gc(seq):.2f}%  •  window {w} bp step {step}  •  "
                               f"min {lo[1]:.1f}% @ {lo[0]:,}  •  max {hi[1]:.1f}% @ {hi[0]:,}")


# ====================================================================== #
class RevCompTab(QWidget):
    def __init__(self, core, viewer_getter, parent=None):
        super().__init__(parent)
        self.core = core
        self._get_viewer = viewer_getter
        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        b_sel = QPushButton("Reverse complement of selection"); b_sel.setProperty("primary", "true")
        b_sel.clicked.connect(self._from_selection)
        b_all = QPushButton("Whole sequence")
        b_all.clicked.connect(self._whole)
        row.addWidget(b_sel); row.addWidget(b_all); row.addStretch()
        layout.addLayout(row)
        layout.addWidget(QLabel("Input (or paste any sequence):"))
        self._in = QTextEdit(); self._in.setFont(theme.mono_font(10)); self._in.setMaximumHeight(110)
        self._in.textChanged.connect(self._compute)
        layout.addWidget(self._in)
        self._mode = QComboBox(); self._mode.addItems(["Reverse complement", "Complement", "Reverse"])
        self._mode.currentIndexChanged.connect(self._compute)
        layout.addWidget(self._mode)
        layout.addWidget(QLabel("Output:"))
        self._out = QTextEdit(); self._out.setReadOnly(True); self._out.setFont(theme.mono_font(10))
        layout.addWidget(self._out, 1)
        row2 = QHBoxLayout()
        b_copy = QPushButton("Copy output"); b_copy.clicked.connect(lambda: QApplication.clipboard().setText(self._out.toPlainText().replace("\n", "")))
        row2.addWidget(b_copy); row2.addStretch()
        self._info = QLabel(""); self._info.setProperty("role", "dim")
        row2.addWidget(self._info)
        layout.addLayout(row2)

    def _from_selection(self):
        v = self._get_viewer()
        s = v.get_selected_text() if v else ""
        if s:
            self._in.setPlainText(s)
        else:
            self._info.setText("Select a region in the sequence view first.")

    def _whole(self):
        self._in.setPlainText(self.core.seq_str)

    def _compute(self):
        s = clean_sequence(self._in.toPlainText())
        m = self._mode.currentIndex()
        if m == 0:
            out = s.translate(COMPLEMENT)[::-1]
        elif m == 1:
            out = s.translate(COMPLEMENT)
        else:
            out = s[::-1]
        self._out.setPlainText("\n".join(out[i:i + 70] for i in range(0, len(out), 70)))
        self._info.setText(f"{len(s):,} nt" if s else "")


# ====================================================================== #
class CodonTab(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        self._mode = QComboBox()
        self._mode.addItems(["Protein → DNA (back-translate, E. coli usage)", "DNA → optimised DNA (E. coli)"])
        layout.addWidget(self._mode)
        layout.addWidget(QLabel("Input:"))
        self._in = QTextEdit(); self._in.setFont(theme.mono_font(10)); self._in.setMaximumHeight(110)
        self._in.setPlaceholderText("Protein (one-letter) or in-frame CDS…")
        layout.addWidget(self._in)
        row = QHBoxLayout()
        self._strategy = QComboBox(); self._strategy.addItems(["Most frequent codon", "Usage-weighted (diverse)"])
        row.addWidget(QLabel("Codon choice:")); row.addWidget(self._strategy)
        self._add_stop = QCheckBox("Append stop (TAA)"); self._add_stop.setChecked(True)
        row.addWidget(self._add_stop)
        btn = QPushButton("Run"); btn.setProperty("primary", "true"); btn.clicked.connect(self._run)
        row.addWidget(btn); row.addStretch()
        layout.addLayout(row)
        layout.addWidget(QLabel("Output:"))
        self._out = QTextEdit(); self._out.setReadOnly(True); self._out.setFont(theme.mono_font(10))
        layout.addWidget(self._out, 1)
        row2 = QHBoxLayout()
        b_copy = QPushButton("Copy"); b_copy.clicked.connect(lambda: QApplication.clipboard().setText(self._out.toPlainText().replace("\n", "")))
        row2.addWidget(b_copy); row2.addStretch()
        self._info = QLabel(""); self._info.setProperty("role", "dim"); self._info.setWordWrap(True)
        row2.addWidget(self._info, 1)
        layout.addLayout(row2)

    def _run(self):
        raw = self._in.toPlainText().strip().upper()
        if not raw:
            return
        weighted = self._strategy.currentIndex() == 1
        if self._mode.currentIndex() == 0:
            prot = "".join(ch for ch in raw if ch in "ACDEFGHIKLMNPQRSTVWY*")
            if self._add_stop.isChecked() and not prot.endswith("*"):
                prot += "*"
            dna = back_translate(prot, "weighted" if weighted else "best", seed=7)
            opt = CodonOptimizer()
            _, cai = opt.optimize(dna)
            check = translate(dna)
            ok = check == prot.rstrip("*")
            self._out.setPlainText("\n".join(dna[i:i + 60] for i in range(0, len(dna), 60)))
            self._info.setText(f"{len(prot)} aa → {len(dna)} nt  •  CAI (E. coli) {cai:.3f}  •  GC {gc_content(dna):.1f}%  •  "
                               f"back-translation verified: {'yes' if ok else 'no'}")
        else:
            dna = clean_sequence(raw)
            opt = CodonOptimizer()
            _, cai_before = opt.optimize(dna)
            if weighted:
                prot = translate(dna)
                # keep any trailing stop
                stop = "*" if len(dna) >= 3 and dna[len(prot) * 3:len(prot) * 3 + 3] in ("TAA", "TAG", "TGA") else ""
                result = back_translate(prot + stop, "weighted", seed=7)
                cai = opt.optimize(result)[1]
            else:
                result, cai = opt.optimize(dna)
            self._out.setPlainText("\n".join(result[i:i + 60] for i in range(0, len(result), 60)))
            self._info.setText(f"{len(dna)} nt  •  CAI before {cai_before:.3f} → after {cai:.3f}  •  "
                               f"GC {gc_content(dna):.1f}% → {gc_content(result):.1f}%")


# ====================================================================== #
class TranslateTab(QWidget):
    def __init__(self, core, viewer_getter, parent=None):
        super().__init__(parent)
        self.core = core
        self._get_viewer = viewer_getter
        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        self._frame = QComboBox(); self._frame.addItems(["+1", "+2", "+3", "−1", "−2", "−3", "All six"])
        row.addWidget(QLabel("Frame:")); row.addWidget(self._frame)
        self._src = QComboBox(); self._src.addItems(["Selection", "Whole sequence"])
        row.addWidget(self._src)
        b = QPushButton("Translate"); b.setProperty("primary", "true"); b.clicked.connect(self._run)
        row.addWidget(b); row.addStretch()
        layout.addLayout(row)
        self._out = QTextEdit(); self._out.setReadOnly(True); self._out.setFont(theme.mono_font(10))
        layout.addWidget(self._out, 1)

    def _run(self):
        v = self._get_viewer()
        seq = (v.get_selected_text() if v else "") if self._src.currentIndex() == 0 else self.core.seq_str
        if not seq:
            seq = self.core.seq_str
        t = Translator()
        f = self._frame.currentText()
        if f == "All six":
            res = t.all_frames(seq)
            self._out.setPlainText("\n\n".join(f"Frame {k}:\n{v_}" for k, v_ in res.items()))
        else:
            strand = 1 if f.startswith("+") else -1
            frame = int(f[1:])
            prot = t.translate(seq, frame=frame, strand=strand)
            self._out.setPlainText("\n".join(prot[i:i + 70] for i in range(0, len(prot), 70)))


# ====================================================================== #
class SmartToolsPanel(QWidget):
    region_selected = Signal(int, int)
    position_clicked = Signal(int)

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self._seq_viewer = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        tabs = QTabWidget()
        getter = lambda: self._seq_viewer
        self.orf = ORFTab(core_engine)
        self.orf.region_selected.connect(self.region_selected)
        self.gc = GCTab(core_engine)
        self.gc.position_clicked.connect(self.position_clicked)
        tabs.addTab(self.orf, "ORF Finder")
        tabs.addTab(self.gc, "GC% Plot")
        tabs.addTab(RevCompTab(core_engine, getter), "Reverse Complement")
        tabs.addTab(TranslateTab(core_engine, getter), "Translate")
        tabs.addTab(CodonTab(), "Codon Optimisation")
        layout.addWidget(tabs)

    def set_sequence_viewer(self, viewer):
        self._seq_viewer = viewer
