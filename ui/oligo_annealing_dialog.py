"""Dialog for annealing a complementary oligo pair."""

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (QCheckBox, QDialog, QDialogButtonBox, QFormLayout,
                               QLabel, QLineEdit, QMessageBox, QTextEdit,
                               QVBoxLayout)

from cloning.oligo_annealing import anneal_oligos


class OligoAnnealingDialog(QDialog):
    open_in_new_tab = Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Anneal Oligos")
        self.resize(570, 510)
        self.product = None
        self.report = None

        layout = QVBoxLayout(self)
        form = QFormLayout()
        self.top_name = QLineEdit("Top Oligo")
        self.top_sequence = QTextEdit()
        self.top_sequence.setPlaceholderText("Enter the top oligo 5′ to 3′")
        self.top_sequence.setMaximumHeight(68)
        self.bottom_name = QLineEdit("Bottom Oligo")
        self.bottom_sequence = QTextEdit()
        self.bottom_sequence.setPlaceholderText("Enter the bottom oligo 5′ to 3′")
        self.bottom_sequence.setMaximumHeight(68)
        self.product_name = QLineEdit("Annealed oligos")
        form.addRow("Top oligo name", self.top_name)
        form.addRow("Top oligo (5′ → 3′)", self.top_sequence)
        form.addRow("Bottom oligo name", self.bottom_name)
        form.addRow("Bottom oligo (5′ → 3′)", self.bottom_sequence)
        form.addRow("Product name", self.product_name)
        layout.addLayout(form)

        self.fill = QCheckBox("Fill in 5′ overhangs")
        self.fill.setToolTip("Mark filled end regions in red in the new sequence view.")
        layout.addWidget(self.fill)
        self.preview = QLabel("Enter a complementary oligo pair to preview the overlap.")
        self.preview.setWordWrap(True)
        self.preview.setMinimumHeight(66)
        layout.addWidget(self.preview)
        self.sequence_preview = QTextEdit()
        self.sequence_preview.setReadOnly(True)
        self.sequence_preview.setPlaceholderText("The assembled double-stranded sequence will appear here.")
        layout.addWidget(self.sequence_preview, 1)

        self.buttons = QDialogButtonBox(QDialogButtonBox.Cancel)
        self.create_button = self.buttons.addButton("Anneal", QDialogButtonBox.AcceptRole)
        self.create_button.setEnabled(False)
        self.buttons.rejected.connect(self.reject)
        self.create_button.clicked.connect(self._create)
        layout.addWidget(self.buttons)

        for widget in (self.top_sequence, self.bottom_sequence):
            widget.textChanged.connect(self._update_preview)
        self.fill.toggled.connect(self._update_preview)
        self.product_name.textChanged.connect(self._update_preview)
        self._update_preview()

    def _update_preview(self, *_):
        try:
            product, report = anneal_oligos(
                self.top_sequence.toPlainText(), self.bottom_sequence.toPlainText(),
                self.product_name.text(), self.fill.isChecked())
        except ValueError as exc:
            self.product = self.report = None
            self.preview.setText(str(exc))
            self.sequence_preview.clear()
            self.create_button.setEnabled(False)
            return

        self.product, self.report = product, report
        tm = report["overlap_tm_c"]
        tm_text = "unavailable" if tm is None else f"{tm:.1f} °C (estimate)"
        self.preview.setText(
            f"Exact overlap: {report['overlap_length']} bp · Tm: {tm_text}\n"
            f"5′ overhangs: left {len(report['left_5prime_overhang'])} bp, "
            f"right {len(report['right_5prime_overhang'])} bp\n"
            f"Product: {len(product):,} bp · linear"
        )
        self.sequence_preview.setPlainText(product.seq)
        self.create_button.setEnabled(True)

    def _create(self):
        if self.product is None:
            return
        product, report = anneal_oligos(
            self.top_sequence.toPlainText(), self.bottom_sequence.toPlainText(),
            self.product_name.text(), self.fill.isChecked())
        product.comments += ("\n\nTop oligo: " + (self.top_name.text().strip() or "Top Oligo") +
                             "\nBottom oligo: " + (self.bottom_name.text().strip() or "Bottom Oligo"))
        self.open_in_new_tab.emit(product)
        self.accept()
