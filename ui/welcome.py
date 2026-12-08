"""Document start screen, with useful actions instead of an empty canvas."""
from PySide6.QtWidgets import QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton
from PySide6.QtCore import Signal

class WelcomePage(QWidget):
    new_requested = Signal()
    open_requested = Signal()
    example_requested = Signal()
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(48, 40, 48, 40)
        layout.addStretch()
        brand = QLabel("GOVINDE  /  GENE EDITOR")
        brand.setProperty("role", "dim")
        layout.addWidget(brand)
        title = QLabel("Start with your DNA.")
        title.setStyleSheet("font-size: 32px; font-weight: 600;")
        layout.addWidget(title)
        text = QLabel("View your construct, edit its sequence, and explore your cloning plan.")
        text.setWordWrap(True)
        layout.addWidget(text)
        layout.addSpacing(24)
        row = QHBoxLayout()
        for label, signal in [("Open sequence...", self.open_requested),
                              ("Create DNA...", self.new_requested),
                              ("Explore example", self.example_requested)]:
            button = QPushButton(label)
            button.setMinimumHeight(44)
            button.clicked.connect(signal.emit)
            row.addWidget(button)
        layout.addLayout(row)
        layout.addSpacing(24)
        hint = QLabel("1  Open a .dna, GenBank, FASTA or Govinde document.\n\n"
                      "2  Switch between Map, Sequence, Features and Primers above the document.\n\n"
                      "3  Use Actions for PCR, digests and cloning. Save your work with Ctrl+S.")
        hint.setWordWrap(True)
        hint.setProperty("role", "dim")
        layout.addWidget(hint)
        layout.addStretch()
