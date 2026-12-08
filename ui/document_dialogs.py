"""Single-step sequence creation and document notes."""
from PySide6.QtWidgets import (QDialog, QFormLayout, QLineEdit, QTextEdit, QComboBox,
                              QDialogButtonBox, QMessageBox, QWidget, QPushButton)
from core.sequence import normalize_dna

class NewSequenceDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Create DNA sequence")
        self.resize(620, 440)
        form = QFormLayout(self)
        self.name = QLineEdit("Untitled")
        self.topology = QComboBox()
        self.topology.addItems(["circular", "linear"])
        self.bases = QTextEdit()
        self.bases.setPlaceholderText("Paste DNA bases here, or leave empty to begin typing.\nIUPAC ambiguity codes and whitespace are accepted.")
        form.addRow("Name", self.name)
        form.addRow("Topology", self.topology)
        form.addRow("DNA sequence", self.bases)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.button(QDialogButtonBox.Ok).setText("Create sequence")
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        form.addRow(buttons)
        self.dna = ""
    def accept(self):
        try:
            self.dna = normalize_dna(self.bases.toPlainText())
        except ValueError as exc:
            QMessageBox.warning(self, "Check DNA sequence", str(exc))
            return
        super().accept()

class NotesPanel(QWidget):
    def __init__(self, core, parent=None):
        super().__init__(parent)
        self.core = core
        form = QFormLayout(self)
        self.name, self.source = QLineEdit(), QLineEdit()
        self.description, self.comments = QTextEdit(), QTextEdit()
        form.addRow("Name", self.name)
        form.addRow("Source", self.source)
        form.addRow("Description", self.description)
        form.addRow("Notes", self.comments)
        apply = QPushButton("Apply notes")
        apply.clicked.connect(self.apply)
        form.addRow(apply)
        core.subscribe("sequence_loaded", lambda *_: self.refresh())
        core.subscribe("sequence_edited", lambda *_: self.refresh())
    def refresh(self):
        seq = self.core.sequence
        if seq is not None:
            self.name.setText(seq.name)
            self.source.setText(seq.source)
            self.description.setPlainText(seq.description)
            self.comments.setPlainText(seq.comments)
    def apply(self):
        if self.core.sequence is not None:
            self.core.update_metadata(self.name.text().strip() or "Untitled", self.description.toPlainText(),
                                      self.comments.toPlainText(), self.source.text())
