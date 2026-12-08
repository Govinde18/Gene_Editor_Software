"""PCR simulation window.

* Pick forward / reverse primers (from My Primers or typed in)
* Binding sites found by 3'-anchored matching (5' tails allowed)
* Amplicon diagram showing the actual template sequence at both binding sites
* Amplification curve (product vs cycle) and melt curve (−dF/dT vs T)
* Primer validation: hairpin, self-/cross-dimer, GC clamp, Tm difference
* Export amplicon as FASTA / open as new tab
"""

from __future__ import annotations
import math
from typing import Optional

from PySide6.QtWidgets import (
    QDialog, QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QGroupBox,
    QLabel, QLineEdit, QComboBox, QPushButton, QTextEdit, QSpinBox,
    QDoubleSpinBox, QScrollArea, QTableWidget, QTableWidgetItem, QHeaderView, QProgressBar, QFileDialog, QSplitter, QTabWidget, QApplication, QMessageBox,
)
from PySide6.QtCore import Qt, Signal, QRectF, QPointF
from PySide6.QtGui import QPainter, QColor, QPen, QBrush, QFontMetrics, QPainterPath, QLinearGradient

import ui.theme as theme
from core.primers import Primer as CorePrimer, reverse_complement
from core.sequence import Sequence, clean_sequence, COMPLEMENT
from core.features import Feature
from primer_design.tm_calculator import tm_nearest_neighbor, gc_content
from primer_design.secondary_structure import detect_hairpin, detect_dimer, check_gc_clamp


def _primer_fwd_color():
    return theme.c("primer_fwd")


def _primer_rev_color():
    return theme.c("primer_rev")


def amplicon_tm(seq: str, na_mM: float = 50.0) -> float:
    """Tm of a long duplex (Marmur/Schildkraut-style with salt correction)."""
    n = max(1, len(seq))
    gc = gc_content(seq)
    return 81.5 + 16.6 * math.log10(na_mM / 1000.0) + 0.41 * gc - 675.0 / n


from core.pcr_plan import PCRResult, restore_pcr_products
from core.pcr_evidence import product_evidence, selected_evidence_text
from ui.analysis_job import AnalysisJob
from core.compatibility import content_fingerprint


# ---------------------------------------------------------------------- #
class AmpliconDiagram(QWidget):
    """Template line with primer arrows, plus the actual sequence at both binding sites."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.result: Optional[PCRResult] = None
        self.setMinimumHeight(420)
        theme.subscribe(self.update)

    def set_result(self, r: Optional[PCRResult]):
        self.result = r
        if r:
            cw=QFontMetrics(theme.mono_font(10)).horizontalAdvance("G")
            self.setMinimumWidth(max(650,(max(len(r.fwd.sequence),len(r.rev.sequence))+24)*cw+150))
        self.update()

    def paintEvent(self, e):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.setRenderHint(QPainter.TextAntialiasing)
        p.fillRect(self.rect(), QColor(theme.c("surface")))
        r = self.result
        w, h = self.width(), self.height()
        if r is None:
            p.setPen(QColor(theme.c("text_dim")))
            p.setFont(theme.ui_font(11))
            p.drawText(self.rect(), Qt.AlignCenter, "Choose a forward and a reverse primer that bind the template")
            return

        from ui.primer_colors import primer_color
        fwd_col = QColor(primer_color(r.fwd))
        rev_col = QColor(primer_color(r.rev))
        text = QColor(theme.c("text"))
        dim = QColor(theme.c("text_dim"))

        # ---- schematic
        y = 58
        margin = 30
        p.setPen(QPen(QColor(theme.c("backbone")), 3))
        p.drawLine(QPointF(margin, y), QPointF(w - margin, y))
        p.setPen(QPen(QColor(theme.c("backbone")), 1))
        p.drawLine(QPointF(margin, y + 5), QPointF(w - margin, y + 5))
        # amplicon body
        ax1, ax2 = margin + 60, w - margin - 60
        grad = QLinearGradient(ax1, 0, ax2, 0)
        grad.setColorAt(0, fwd_col); grad.setColorAt(1, rev_col)
        p.setPen(Qt.NoPen)
        col = QColor(theme.c("accent")); col.setAlpha(45)
        p.setBrush(QBrush(col))
        p.drawRoundedRect(QRectF(ax1, y - 12, ax2 - ax1, 30), 4, 4)
        # forward arrow
        p.setPen(QPen(fwd_col, 3))
        p.drawLine(QPointF(ax1, y - 8), QPointF(ax1 + 50, y - 8))
        tri = QPainterPath(); tri.moveTo(ax1 + 56, y - 8); tri.lineTo(ax1 + 48, y - 13); tri.lineTo(ax1 + 48, y - 3); tri.closeSubpath()
        p.fillPath(tri, fwd_col)
        # reverse arrow
        p.setPen(QPen(rev_col, 3))
        p.drawLine(QPointF(ax2 - 50, y + 12), QPointF(ax2, y + 12))
        tri = QPainterPath(); tri.moveTo(ax2 - 56, y + 12); tri.lineTo(ax2 - 48, y + 7); tri.lineTo(ax2 - 48, y + 17); tri.closeSubpath()
        p.fillPath(tri, rev_col)
        p.setFont(theme.ui_font(8, bold=True))
        p.setPen(fwd_col)
        p.drawText(QPointF(ax1, y - 18), r.fwd.name)
        p.setPen(rev_col)
        fm = QFontMetrics(p.font())
        p.drawText(QPointF(ax2 - fm.horizontalAdvance(r.rev.name), y + 30), r.rev.name)
        p.setPen(text)
        p.setFont(theme.ui_font(9))
        p.drawText(QRectF(ax1, y - 40, ax2 - ax1, 16), Qt.AlignCenter,
                   f"{r.size:,} bp amplicon  •  {r.template.name} {r.f_start + 1:,}…{r.r_end:,}"
                   + ("  (spans origin)" if r.wraps else ""))

        # ---- binding-site sequences
        mono = theme.mono_font(10)
        p.setFont(mono)
        fm = QFontMetrics(mono)
        cw = fm.horizontalAdvance("G")
        y0 = 128
        t = r.template.seq
        n = len(t)

        def seg(a, b):
            return "".join(t[i % n] if r.template.is_circular or 0<=i<n else " " for i in range(a, b))

        # forward site: context 8 bp before, binding region, 8 after
        fb = r.f_end - r.f_start
        ctx = 8
        top_f = seg(r.f_start - ctx, r.f_end + ctx)
        bot_f = top_f.translate(COMPLEMENT)
        x0 = margin + max(0,len(r.f_tail)-ctx)*cw + 30
        p.setPen(dim)
        p.drawText(QPointF(x0, y0 - 16), f"Forward primer 5'→3' anneals at {r.f_start + 1:,}–{r.f_end:,}  |  {len(r.f_tail)} nt unmatched 5' prefix")
        # primer line (with tail shown left of the binding region)
        prim = r.fwd.sequence
        tail = r.f_tail
        px = x0 + (ctx - len(tail)) * cw
        p.setPen(fwd_col)
        p.drawText(QPointF(px, y0), prim)
        p.setPen(dim)
        p.drawText(QPointF(px - 3 * cw, y0), "5'-")
        p.drawText(QPointF(px + len(prim) * cw, y0), "-3'")
        # pairing bars
        p.setPen(QPen(dim, 1))
        for i in range(fb):
            x = x0 + (ctx + i) * cw + cw / 2
            p.drawLine(QPointF(x, y0 + 3), QPointF(x, y0 + 7))
        p.setPen(text)
        p.drawText(QPointF(x0, y0 + 18), top_f)
        p.setPen(dim)
        p.drawText(QPointF(x0, y0 + 18 + fm.height()), bot_f)
        p.setFont(theme.ui_font(8))
        p.setPen(dim)
        p.drawText(QPointF(x0 + len(top_f) * cw + 8, y0 + 18), f"{r.f_end + ctx:,}")
        p.drawText(QPointF(x0 - 2, y0 + 18 + 2 * fm.height() + 2), f"template {r.f_start - ctx + 1:,}")

        # reverse site
        y1 = y0 + 4 * fm.height() + 44
        p.setFont(mono)
        rb = r.r_end - r.r_start
        top_r = seg(r.r_start - ctx, r.r_end + ctx)
        bot_r = top_r.translate(COMPLEMENT)
        p.setPen(dim)
        p.setFont(theme.ui_font(8))
        p.drawText(QPointF(x0, y1 - 16), f"Reverse primer anneals to the bottom strand at {r.r_start + 1:,}–{r.r_end:,} (shown 3'→5')")
        p.setFont(mono)
        p.setPen(text)
        p.drawText(QPointF(x0, y1), top_r)
        p.setPen(dim)
        p.drawText(QPointF(x0, y1 + fm.height()), bot_r)
        # reverse primer written 3'->5' under the bottom strand, aligned with binding region
        rprim_rev = r.rev.sequence[::-1]      # 3'->5'
        r_tail = r.r_tail
        rx = x0 + ctx * cw
        p.setPen(QPen(dim, 1))
        for i in range(rb):
            x = x0 + (ctx + i) * cw + cw / 2
            p.drawLine(QPointF(x, y1 + fm.height() + 3), QPointF(x, y1 + fm.height() + 7))
        p.setPen(rev_col)
        ry = y1 + 2 * fm.height() + 4
        p.drawText(QPointF(rx, ry), rprim_rev)
        p.setPen(dim)
        p.drawText(QPointF(rx - 3 * cw, ry), "3'-")
        p.drawText(QPointF(rx + len(rprim_rev) * cw, ry), "-5'")
        if r_tail:
            p.setFont(theme.ui_font(8))
            p.drawText(QPointF(rx + rb * cw + 4, ry + fm.height()), f"5' tail ({len(r_tail)} nt)")


# ---------------------------------------------------------------------- #
class CurvePlot(QWidget):
    """Amplification curve (product per cycle) and melt curve (−dF/dT)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.result: Optional[PCRResult] = None
        self.cycles = 30
        self.efficiency = 0.95
        self.setMinimumHeight(220)
        theme.subscribe(self.update)

    def set_result(self, r: Optional[PCRResult], cycles: int, efficiency: float):
        self.result, self.cycles, self.efficiency = r, cycles, efficiency
        self.update()

    def amplification(self) -> list[float]:
        """Relative product yield per cycle with a logistic plateau."""
        out = []
        cap = 1.0
        y = 1e-6
        for _ in range(self.cycles + 1):
            out.append(y)
            y = y + self.efficiency * y * (1 - y / cap)
        return out

    def melt(self) -> list[tuple[float, float]]:
        r = self.result
        if not r or r.tm is None:
            return []
        tm = r.tm
        width = 1.6 + 0.4 * (1 - min(1, r.size / 3000))
        pts = []
        for i in range(0, 401):
            T = 60 + i * 0.1
            # -dF/dT of a sigmoidal melt is a Gaussian-like peak at Tm
            v = math.exp(-((T - tm) ** 2) / (2 * width ** 2))
            # primer-dimer shoulder if dimers are predicted (small, ~72 °C)
            if getattr(r, "dimer_flag", False):
                v += 0.18 * math.exp(-((T - 74) ** 2) / (2 * 2.0 ** 2))
            pts.append((T, v))
        return pts

    def paintEvent(self, e):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), QColor(theme.c("surface")))
        w, h = self.width(), self.height()
        if not self.result:
            p.setPen(QColor(theme.c("text_dim")))
            p.drawText(self.rect(), Qt.AlignCenter, "No amplicon")
            return
        half = w // 2
        self._plot(p, QRectF(8, 8, half - 16, h - 16), "Amplification", "cycle", "product",
                   [(i, v) for i, v in enumerate(self.amplification())], theme.c("accent"))
        self._plot(p, QRectF(half + 8, 8, half - 16, h - 16), (f"Melt curve (Tm ≈ {self.result.tm:.1f} °C)" if self.result.tm is not None else "Melt curve unavailable: ambiguous sequence"),
                   "temperature (°C)", "−dF/dT", self.melt(), theme.c("enzyme"))

    def _plot(self, p: QPainter, rect: QRectF, title: str, xl: str, yl: str,
              pts: list[tuple[float, float]], color: str):
        text = QColor(theme.c("text"))
        dim = QColor(theme.c("text_dim"))
        p.setFont(theme.ui_font(9, bold=True))
        p.setPen(text)
        p.drawText(QRectF(rect.left(), rect.top(), rect.width(), 16), Qt.AlignLeft, title)
        plot = QRectF(rect.left() + 34, rect.top() + 22, rect.width() - 42, rect.height() - 44)
        p.setPen(QPen(QColor(theme.c("border")), 1))
        p.drawRect(plot)
        if not pts:
            return
        xs = [a for a, _ in pts]
        ys = [b for _, b in pts]
        x0, x1 = min(xs), max(xs)
        y1 = max(ys) or 1.0
        path = QPainterPath()
        for i, (x, y) in enumerate(pts):
            px = plot.left() + (x - x0) / max(1e-9, (x1 - x0)) * plot.width()
            py = plot.bottom() - (y / y1) * plot.height()
            if i == 0:
                path.moveTo(px, py)
            else:
                path.lineTo(px, py)
        p.setPen(QPen(QColor(color), 2))
        p.drawPath(path)
        p.setFont(theme.ui_font(7))
        p.setPen(dim)
        p.drawText(QPointF(plot.left(), plot.bottom() + 12), f"{x0:g}")
        p.drawText(QPointF(plot.right() - 24, plot.bottom() + 12), f"{x1:g}")
        p.drawText(QRectF(plot.left(), plot.bottom() + 8, plot.width(), 14), Qt.AlignCenter, xl)
        p.save()
        p.translate(rect.left() + 8, plot.center().y())
        p.rotate(-90)
        p.drawText(QRectF(-60, -6, 120, 12), Qt.AlignCenter, yl)
        p.restore()


# ---------------------------------------------------------------------- #
class PCRWindow(QDialog):
    open_in_new_tab = Signal(object)     # Sequence

    def __init__(self, core, fwd: CorePrimer | None = None, rev: CorePrimer | None = None, parent=None,region=None):
        super().__init__(parent)
        self.core = core
        self._workspace=None;self._initial_region=region
        self.setWindowTitle(f"PCR — {core.display_name}")
        self.resize(1150, 820)
        self.result: Optional[PCRResult] = None
        self._build_ui()
        self._fill_primers(fwd, rev)
        self._run()
        self._source_events=('sequence_loaded','sequence_edited','features_changed','primers_changed')
        for event in self._source_events:self.core.subscribe(event,self._invalidate)
        self.finished.connect(self._disconnect_source)

    def _disconnect_source(self,*_):
        for event in self._source_events:self.core.unsubscribe(event,self._invalidate)

    def _build_ui(self):
        layout = QVBoxLayout(self)
        top = QGroupBox("Primers")
        form = QHBoxLayout(top)

        left = QFormLayout()
        self._fwd_combo = QComboBox()
        self._fwd_combo.setEditable(False)
        self._fwd_seq = QLineEdit(); self._fwd_seq.setFont(theme.mono_font(10))
        self._fwd_seq.setPlaceholderText("Forward primer 5'→3'")
        left.addRow("Forward:", self._fwd_combo)
        left.addRow("", self._fwd_seq)
        right = QFormLayout()
        self._rev_combo = QComboBox()
        self._rev_seq = QLineEdit(); self._rev_seq.setFont(theme.mono_font(10))
        self._rev_seq.setPlaceholderText("Reverse primer 5'→3'")
        right.addRow("Reverse:", self._rev_combo)
        right.addRow("", self._rev_seq)
        form.addLayout(left, 1)
        form.addLayout(right, 1)

        params = QFormLayout()
        self._cycles = QSpinBox(); self._cycles.setRange(5, 50); self._cycles.setValue(30)
        self._eff = QDoubleSpinBox(); self._eff.setRange(0.5, 1.0); self._eff.setSingleStep(0.05); self._eff.setValue(0.95)
        self._min_match = QSpinBox(); self._min_match.setRange(8, 100); self._min_match.setValue(12)
        params.addRow("Cycles:", self._cycles)
        params.addRow("Efficiency:", self._eff)
        params.addRow("Min 3' match:", self._min_match)
        form.addLayout(params)
        layout.addWidget(top)

        run_row = QHBoxLayout()
        b_run = self._run_button = QPushButton("Run PCR")
        b_run.setProperty("primary", "true")
        b_run.clicked.connect(self._run)
        run_row.addWidget(b_run)
        from ui.pcr_workspace import PCRStatusLabel
        self._status = PCRStatusLabel("")
        self._status.setWordWrap(True)
        run_row.addWidget(self._status, 1)
        self._progress=QProgressBar();self._progress.setRange(0,0);self._progress.setFixedWidth(100);self._progress.hide();run_row.addWidget(self._progress)
        self._cancel=QPushButton('Cancel');self._cancel.setEnabled(False);self._cancel.clicked.connect(self._cancel_search);run_row.addWidget(self._cancel)
        layout.addLayout(run_row)
        self._products=QComboBox();self._products.setToolTip('Choose a specific inward-facing binding-site pair. Repeated sites are never selected automatically.')
        self._products.currentIndexChanged.connect(self._choose_product);layout.addWidget(self._products)
        self._plans=[];self._source_fingerprint=None
        for edit in (self._fwd_seq,self._rev_seq):edit.textChanged.connect(self._invalidate)
        self._min_match.valueChanged.connect(self._invalidate)

        self._fwd_combo.currentIndexChanged.connect(lambda i: self._pick(self._fwd_combo, self._fwd_seq))
        self._rev_combo.currentIndexChanged.connect(lambda i: self._pick(self._rev_combo, self._rev_seq))
        for w in (self._cycles, self._eff):
            w.valueChanged.connect(self._refresh_curves)

        tabs = self._tabs = QTabWidget()
        self._product_page=QWidget();products_layout=QVBoxLayout(self._product_page)
        products_note=QLabel('Select a row to review that predicted product. Products are ordered by size; repeated sites require an explicit choice.');products_note.setWordWrap(True);products_layout.addWidget(products_note)
        self._product_table=QTableWidget(0,8);self._product_table.setHorizontalHeaderLabels(['Product bp','Forward region','Reverse region','Forward Tm (°C)','Reverse Tm (°C)','F 5′ prefix nt','R 5′ prefix nt','Across origin']);self._product_table.setEditTriggers(QTableWidget.NoEditTriggers);self._product_table.setSelectionBehavior(QTableWidget.SelectRows);self._product_table.setSelectionMode(QTableWidget.SingleSelection);self._product_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self._product_table.horizontalHeader().setStretchLastSection(True);self._product_table.itemSelectionChanged.connect(self._table_selected);products_layout.addWidget(self._product_table)
        tabs.addTab(self._product_page,'Products')
        self._diagram = AmpliconDiagram()
        diagram_scroll=QScrollArea();diagram_scroll.setWidgetResizable(True);diagram_scroll.setWidget(self._diagram)
        tabs.addTab(diagram_scroll, "Amplicon")
        self._curves = CurvePlot()
        self._evidence=QTextEdit();self._evidence.setReadOnly(True);self._evidence.setLineWrapMode(QTextEdit.NoWrap);self._evidence.setStyleSheet(f'QTextEdit {{font-family: "{theme.mono_font(10).family()}"; font-size: 10pt;}}');tabs.addTab(self._evidence,'Binding evidence')
        tabs.addTab(self._curves, "Illustrative curves")
        self._curves.setToolTip("Idealized curves from user-selected efficiency and calculated Tm; these are not measured qPCR or melt data.")
        self._valid = QTextEdit(); self._valid.setReadOnly(True); self._valid.setFont(theme.mono_font(9))
        tabs.addTab(self._valid, "Primer validation")
        self._seq_view = QTextEdit(); self._seq_view.setReadOnly(True); self._seq_view.setFont(theme.mono_font(9))
        tabs.addTab(self._seq_view, "Amplicon sequence")
        layout.addWidget(tabs, 1)

        bottom = QHBoxLayout()
        b_fasta = QPushButton("Export FASTA…")
        b_fasta.clicked.connect(self._export_fasta)
        b_copy = QPushButton("Copy sequence")
        b_copy.clicked.connect(self._copy_product)
        b_tab = QPushButton("Open amplicon in new tab")
        b_tab.clicked.connect(self._open_tab)
        b_close = QPushButton("Close")
        b_close.clicked.connect(self.accept)
        b_evidence=QPushButton('Copy Evidence');b_evidence.clicked.connect(self._copy_evidence)
        bottom.addWidget(b_fasta); bottom.addWidget(b_copy); bottom.addWidget(b_evidence); bottom.addWidget(b_tab)
        self._product_actions=(b_fasta,b_copy,b_evidence,b_tab)
        bottom.addStretch(); bottom.addWidget(b_close)
        layout.addLayout(bottom)
        for edit in (self._fwd_seq,self._rev_seq):edit.setStyleSheet(f'QLineEdit {{font-family: "{theme.mono_font(10).family()}"; font-size: 10pt;}}')
        for view in (self._valid,self._seq_view):view.setStyleSheet(f'QTextEdit {{font-family: "{theme.mono_font(9).family()}"; font-size: 9pt;}}')
        self._job=AnalysisJob(self);self._job.succeeded.connect(self._completed);self._job.failed.connect(self._search_failed);self._job.busy_changed.connect(self._busy);self.finished.connect(lambda *_:self._job.cancel())
        from ui.pcr_workspace import PCRWorkspace
        self._workspace=PCRWorkspace(self,layout)

    def _fill_primers(self, fwd, rev):
        primers = self.core.sequence.primers if self.core.sequence else []
        for combo in (self._fwd_combo, self._rev_combo):
            combo.blockSignals(True)
            combo.clear()
            combo.addItem("(custom)", None)
            for p in primers:
                combo.addItem(f"{p.name}  {'→' if p.strand == 1 else '←'}", p)
            combo.blockSignals(False)
        if fwd:
            self._fwd_combo.setCurrentIndex(max(0, primers.index(fwd) + 1))
        if rev:
            self._rev_combo.setCurrentIndex(max(0, primers.index(rev) + 1))
        self._pick(self._fwd_combo, self._fwd_seq)
        self._pick(self._rev_combo, self._rev_seq)

    def _pick(self, combo: QComboBox, edit: QLineEdit):
        p = combo.currentData()
        if p is not None:
            edit.setText(p.sequence)

    # ------------------------------------------------------------------ #
    def _run(self):
        self._invalidate()
        if not self.core.sequence or not self.core.seq_str:
            self._status.setText("No template loaded.")
            return
        fs = ''.join(self._fwd_seq.text().split()).upper()
        rs = ''.join(self._rev_seq.text().split()).upper()
        fwd = CorePrimer(name=self._name_for(self._fwd_combo, "Fwd"), sequence=fs)
        rev = CorePrimer(name=self._name_for(self._rev_combo, "Rev"), sequence=rs)
        if any(not 8<=len(p.sequence)<=300 or set(p.sequence)-set('ACGT') for p in (fwd,rev)):
            self._status.setText('Use resolved A/C/G/T primers of 8–300 bases; ambiguous bases are not discarded.');return
        self._source_fingerprint=content_fingerprint(self.core.sequence)
        self._status.setText('Finding PCR sites and compatible products in a local background process…')
        t=self.core.sequence
        self._job.start('pcr_preview',sequence=dict(name=t.name,seq=t.seq,topology=t.topology),first=fwd.to_dict(),second=rev.to_dict(),min_match=self._min_match.value())

    def _busy(self,active):
        self._progress.setVisible(active);self._run_button.setEnabled(not active);self._cancel.setEnabled(active)

    def _cancel_search(self):
        self._invalidate();self._status.setText('PCR search cancelled. No product was selected.')

    def _search_failed(self,message):
        self._invalidate();self._status.setText(message)

    def _completed(self,preview):
        if not self.core.sequence or self._source_fingerprint!=content_fingerprint(self.core.sequence):
            self._search_failed('Template changed. Run PCR again.');return
        try:plans,counts=restore_pcr_products(preview,self.core.sequence)
        except (ValueError,TypeError,KeyError) as error:self._search_failed(str(error));return
        self._plans=plans;self._products.blockSignals(True);self._products.clear();self._products.addItem('Choose a predicted product…' if plans else 'No compatible product')
        self._product_table.blockSignals(True);self._product_table.setRowCount(len(plans))
        for row,r in enumerate(plans):
            n=len(r.template)
            def region(a,b):return f'{a+1}–{b}' if b<=n else f'{a+1}–{n}; 1–{b-n}'
            self._products.addItem(f'{r.size:,} bp | {r.fwd.name}: {region(r.f_start,r.f_end)} → | {r.rev.name}: {region(r.r_start,r.r_end)} ←'+(' | across origin' if r.wraps else ''))
            values=(f'{r.size:,}',region(r.f_start,r.f_end),region(r.r_start,r.r_end),f'{r.fwd.tm:.1f}',f'{r.rev.tm:.1f}',str(len(r.f_tail)),str(len(r.r_tail)),'Yes' if r.wraps else 'No')
            for col,value in enumerate(values):self._product_table.setItem(row,col,QTableWidgetItem(value))
        self._product_table.clearSelection();self._product_table.setCurrentCell(-1,-1);self._product_table.blockSignals(False);self._products.blockSignals(False)
        self._status.setText(f'{counts[0]} / {counts[1]} primer sites; {len(plans)} compatible products. Choose a site pair to review.' if plans else f'{counts[0]} / {counts[1]} primer sites; no supported inward-facing, non-overlapping product.')
        if len(plans)==1:
            self._products.setCurrentIndex(1);self._tabs.setCurrentIndex(1)
        else:self._tabs.setCurrentWidget(self._product_page)

    def _table_selected(self):
        row=self._product_table.currentRow()
        if 0<=row<len(self._plans):self._products.setCurrentIndex(row+1)

    def _invalidate(self,*_):
        self._job.cancel();self.result=None;self._plans=[];self._source_fingerprint=None
        self._products.blockSignals(True);self._products.clear();self._products.blockSignals(False)
        self._product_table.blockSignals(True);self._product_table.setRowCount(0);self._product_table.blockSignals(False)
        self._diagram.set_result(None);self._curves.set_result(None,30,.95);self._valid.clear();self._seq_view.clear();self._evidence.clear()
        for button in self._product_actions:button.setEnabled(False)
        self._status.setText('Inputs changed. Run PCR to review current sites.')

    def _current_product(self):
        if self.result and self.core.sequence and self._source_fingerprint==content_fingerprint(self.core.sequence):return True
        self._invalidate();self._status.setText('Run PCR again: no current product, or the template changed.');return False

    def _choose_product(self,index):
        self.result=None;self._diagram.set_result(None);self._valid.clear();self._seq_view.clear();self._curves.set_result(None,30,.95)
        self._evidence.clear()
        for button in self._product_actions:button.setEnabled(False)
        if not 1<=index<=len(self._plans):
            self._product_table.blockSignals(True);self._product_table.clearSelection();self._product_table.setCurrentCell(-1,-1);self._product_table.blockSignals(False)
            self._status.setText('Choose a predicted product to review.');return
        if not self.core.sequence or self._source_fingerprint!=content_fingerprint(self.core.sequence):
            self._invalidate();self._status.setText('Template changed. Run PCR again.');return
        r=self._plans[index-1];self.result=r
        self._product_table.blockSignals(True);self._product_table.selectRow(index-1);self._product_table.blockSignals(False)
        for button in self._product_actions:button.setEnabled(True)
        fwd,rev=r.fwd,r.rev
        cross=detect_dimer(fwd.sequence,rev.sequence);r.dimer_flag=bool(cross.found and cross.dg<-6)
        tmf,tmr=fwd.tm,rev.tm
        self._status.setText(f'Selected prediction: {r.size:,} bp • GC '+(f'{r.gc:.1f}%' if r.gc is not None else 'unavailable (ambiguous bases)')+f' • annealed-segment Tm {tmf:.1f} / {tmr:.1f} °C. Unmatched 5′ prefixes: {len(r.f_tail)} / {len(r.r_tail)} nt. Reaction success is not predicted.')
        self._diagram.set_result(r);self._refresh_curves()
        self._valid.setPlainText(self._validation_text(fwd,rev,r))
        self._evidence.setPlainText(selected_evidence_text(r,self._min_match.value(),len(self._plans)))
        self._seq_view.setPlainText('\n'.join(r.amplicon[i:i+80] for i in range(0,len(r.amplicon),80)))

    def _name_for(self, combo, default):
        p = combo.currentData()
        return p.name if p is not None else default

    def _refresh_curves(self):
        self._curves.set_result(self.result, self._cycles.value(), self._eff.value())

    def _validation_text(self, fwd: CorePrimer, rev: CorePrimer, r: Optional[PCRResult]) -> str:
        lines = ["Exact 3′-anchored site review; 5′ unmatched prefixes are incorporated into the product.", "Tm uses the annealed segment. Hairpin/dimer checks use the whole oligo and remain heuristic.", ""]
        tms = []
        for p in (fwd, rev):
            s = p.sequence
            tm = p.tm if p.is_bound else tm_nearest_neighbor(s)
            tms.append(tm)
            gc = gc_content(s)
            hp = detect_hairpin(s)
            sd = detect_dimer(s)
            clamp = check_gc_clamp(s)
            flags = []
            if not 18 <= len(s) <= 35:
                flags.append("length outside 18–35 nt")
            if not 40 <= gc <= 65:
                flags.append("GC outside 40–65%")
            if not clamp:
                flags.append("no GC clamp")
            if hp.found and hp.dg < -2:
                flags.append(f"hairpin ΔG {hp.dg:.1f}")
            if sd.found and sd.dg < -5:
                flags.append(f"self-dimer ΔG {sd.dg:.1f}")
            if tm < 52 or tm > 70:
                flags.append(f"Tm {tm:.1f} °C outside 52–70")
            runs = any(b * 5 in s for b in "ACGT")
            if runs:
                flags.append("run of ≥5 identical bases")
            lines += [f"{p.name}: 5'-{s}-3' ({len(s)} nt)",
                      f"  Tm {tm:.1f} °C   GC {gc:.1f}%   GC clamp: {'yes' if clamp else 'no'}",
                      f"  Hairpin: {hp.summary()}",
                      f"  Self-dimer: {sd.summary().splitlines()[0]}",
                      f"  Status: {'OK' if not flags else '; '.join(flags)}", ""]
        cross = detect_dimer(fwd.sequence, rev.sequence)
        lines.append(f"Cross-dimer: {cross.summary()}")
        lines.append(f"Tm difference: {abs(tms[0] - tms[1]):.1f} °C {'(OK)' if abs(tms[0] - tms[1]) <= 5 else '(>5 °C, consider redesign)'}")
        if r:
            lines += ["", f"Amplicon: {r.size:,} bp, "+(f"GC {r.gc:.1f}%, Tm ≈ {r.tm:.1f} °C" if r.gc is not None else "GC/Tm unavailable: ambiguous product bases"),
                      f"Features fully inside amplicon: {', '.join(f.label for f in r.features_in_amplicon()) or 'none'}"]
            lines.extend(r.feature_warnings)
            lines.append(f"Reviewed compatible products: {len(self._plans)}. This selected sequence is a computational proposal.")
        return "\n".join(lines)

    # ------------------------------------------------------------------ #
    def _amplicon_sequence(self,record_history=True) -> Optional[Sequence]:
        if not self._current_product():
            return None
        r = self.result
        s = Sequence(name=f"{r.template.name}_{r.fwd.name}-{r.rev.name}", seq=r.amplicon, topology="linear",
                     description=f"PCR product of {r.template.name} with {r.fwd.name} and {r.rev.name}")
        s.features = r.features_in_amplicon()
        s.file_metadata['pcr_review']=product_evidence(r,self._min_match.value(),len(self._plans))
        s.comments=selected_evidence_text(r,self._min_match.value(),len(self._plans))
        s.features.insert(0, Feature(name=r.fwd.name, type="primer_bind", start=0, end=len(r.fwd.sequence), strand=1))
        s.features.append(Feature(name=r.rev.name, type="primer_bind", start=r.size - len(r.rev.sequence), end=r.size, strand=-1))
        fp = CorePrimer(name=r.fwd.name, sequence=r.fwd.sequence, start=0, end=len(r.fwd.sequence), strand=1)
        rp = CorePrimer(name=r.rev.name, sequence=r.rev.sequence, start=r.size - len(r.rev.sequence), end=r.size, strand=-1)
        fp.compute_tm(); rp.compute_tm()
        s.primers = [fp, rp]
        from core.chemistry import pcr_chemistry
        s.chemistry=pcr_chemistry()
        if self._workspace is not None:
            s.name=self._workspace.product_name.text().strip() or s.name
            s.chemistry=self._workspace.chemistry()
            s.file_metadata['pcr_preparation']=dict(polymerase_ends=self._workspace.polymerase.currentText(),forward_phosphorylated={'yes':True,'no':False}.get(s.chemistry['left_phosphate']),reverse_phosphorylated={'yes':True,'no':False}.get(s.chemistry['right_phosphate']),primer_input_phosphorylated=[box.isChecked() for box in self._workspace.phosphates],duplex_length=r.size)
        if record_history:
            from core.experiment_history import link_product
            link_product(self.core,s,'PCR product: '+s.name,kind='PCR')
        return s

    def _copy_evidence(self):
        if self._current_product():QApplication.clipboard().setText(selected_evidence_text(self.result,self._min_match.value(),len(self._plans)))

    def _copy_product(self):
        if self._current_product():QApplication.clipboard().setText(self.result.amplicon)

    def _export_fasta(self):
        if not self._current_product():
            QMessageBox.information(self, "PCR", "Run PCR and choose a predicted product first.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export amplicon", f"{self.core.display_name}_amplicon.fasta",
                                              "FASTA (*.fasta *.fa)")
        if path:
            s = self._amplicon_sequence()
            if s is None:return
            from core.protein import _atomic_text
            header=(s.name+' '+s.description).replace('\r',' ').replace('\n',' ')
            text='>'+header+'\n'+'\n'.join(s.seq[i:i+60] for i in range(0,len(s.seq),60))+'\n'
            try:_atomic_text(path,text)
            except OSError as error:QMessageBox.warning(self,'PCR export','Could not export sequence: '+str(error))

    def _open_tab(self):
        s = self._amplicon_sequence()
        if s:
            self.open_in_new_tab.emit(s)
            if self._workspace is None or self._workspace.close_after.isChecked():self.accept()
