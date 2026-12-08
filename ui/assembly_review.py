"""Read-only reopening of planner-declared assembly boundaries."""
from copy import deepcopy
from PySide6.QtCore import Qt, Signal, QTimer
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QLabel,
    QTableWidget, QTableWidgetItem, QHeaderView, QPlainTextEdit, QSplitter,
    QPushButton, QSpinBox, QApplication, QFileDialog, QLineEdit)
from core.sequence import Sequence
from core.primers import Primer
from core.assembly_junctions import read_junctions, junction_context
from ui.cloning_preview import CloningPreview


class AssemblyReview(QDialog):
    position_requested = Signal(object)

    def __init__(self, core, parent=None, target_current=None):
        source = core.sequence
        data = read_junctions(source) if source is not None else None
        if data is None:
            raise ValueError('This document has no saved assembly junction coordinates. Preview and assemble a product first; older products do not have inferred boundaries.')
        super().__init__(parent)
        self.core = core
        self.target_current = target_current or (lambda: True)
        self.snapshot = Sequence(name=source.name, seq=source.seq, topology=source.topology,
            features=[f.copy() for f in source.features],
            primers=[Primer.from_dict(p.to_dict()) for p in source.primers],
            dna_colors=deepcopy(source.dna_colors), history_colors=deepcopy(source.history_colors),
            hybridization=deepcopy(source.hybridization),
            file_metadata={'assembly_junctions': deepcopy(data)})
        self.review = data
        self._cache = None
        self._matches = False
        self.setWindowTitle(source.name + ' — Assembly Junction Review')
        self.resize(1180, 800)
        layout = QVBoxLayout(self)
        heading = QLabel('Saved assembly boundaries — read only. Shared homology does not identify a unique biochemical crossover.')
        heading.setWordWrap(True)
        layout.addWidget(heading)
        self.status = QLabel()
        self.status.setTextFormat(Qt.PlainText)
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        self.export_status = QLabel()
        self.export_status.setTextFormat(Qt.PlainText)
        self.export_status.setWordWrap(True)
        self.export_status.hide()
        layout.addWidget(self.export_status)
        controls = QHBoxLayout()
        self.previous = QPushButton('Previous')
        self.next = QPushButton('Next')
        self.previous.clicked.connect(lambda: self.step(-1))
        self.next.clicked.connect(lambda: self.step(1))
        controls.addWidget(self.previous)
        controls.addWidget(self.next)
        controls.addWidget(QLabel('Flank:'))
        self.flank = QSpinBox()
        self.flank.setRange(5, 100)
        self.flank.setValue(20)
        self.flank.setSuffix(' bp')
        self.flank.valueChanged.connect(self.describe)
        controls.addWidget(self.flank)
        controls.addStretch()
        layout.addLayout(controls)
        filters=QHBoxLayout()
        self.filter=QLineEdit()
        self.filter.setPlaceholderText('Filter junctions by fragment name or evidence…')
        self.filter.setClearButtonEnabled(True)
        self.filter.setToolTip('Filter the junction list. Export Review includes all saved junctions.')
        filters.addWidget(self.filter,1)
        self.filter_count=QLabel()
        self.filter_count.setTextFormat(Qt.PlainText)
        filters.addWidget(self.filter_count)
        layout.addLayout(filters)
        self.table = QTableWidget(len(data['junctions']), 3)
        self.table.setHorizontalHeaderLabels(['Left fragment', 'Right fragment', 'Product boundary'])
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setSelectionMode(QTableWidget.SingleSelection)
        for i, row in enumerate(data['junctions']):
            b = row['boundary']
            label = f'before base {b+1}' if b < len(source) else f'after base {b}'
            if source.is_circular and b == 0:
                label += ' (circular closure)'
            for j, text in enumerate((row['left'], row['right'], label)):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.table.setItem(i, j, item)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        self.details.setLineWrapMode(QPlainTextEdit.WidgetWidth)
        right = QSplitter(Qt.Vertical)
        right.addWidget(self.table)
        right.addWidget(self.details)
        right.setSizes([220, 220])
        self.preview = CloningPreview(coordinate_input=False, product=True)
        self.preview.map.set_sequence(self.snapshot)
        split = QSplitter(Qt.Horizontal)
        split.addWidget(self.preview)
        split.addWidget(right)
        split.setSizes([650, 450])
        split.setChildrenCollapsible(False)
        layout.addWidget(split, 1)
        buttons = QHBoxLayout()
        self.go = QPushButton('Show in Document')
        self.go.clicked.connect(self.navigate)
        self.copy = QPushButton('Copy Junction')
        self.copy.clicked.connect(self.copy_evidence)
        self.export_button = QPushButton('Export Review…')
        self.export_button.setToolTip('Export all saved junctions, including those hidden by the list filter.')
        self.export_button.clicked.connect(self.export)
        for button in (self.go, self.copy, self.export_button):
            buttons.addWidget(button)
        buttons.addStretch()
        close = QPushButton('Close')
        close.clicked.connect(self.reject)
        buttons.addWidget(close)
        layout.addLayout(buttons)
        self.table.itemSelectionChanged.connect(self.describe)
        self.table.cellDoubleClicked.connect(lambda *_: self.navigate())
        self.filter.textChanged.connect(self.apply_filter)
        self.timer = QTimer(self)
        self.timer.setInterval(400)
        self.timer.timeout.connect(self.refresh_status)
        self.finished.connect(lambda *_: self.timer.stop())
        self.timer.start()
        self.refresh_status()
        if self.table.rowCount():
            self.table.selectRow(0)
        else:
            self.details.setPlainText('This saved product has no inter-fragment junctions.')
        self.describe()
        self.apply_filter()

    def showEvent(self, event):
        super().showEvent(event)
        # The initial preview is created before the dialog has its final size.
        # Reposition after layout so the first selected boundary stays visible.
        QTimer.singleShot(0, self, self.describe)

    def matches_current(self):
        try:
            sequence = self.core.sequence if self.target_current() else None
        except (RuntimeError, ReferenceError):
            sequence = None
        key = (sequence.seq, sequence.is_circular) if sequence is not None else None
        if key != self._cache:
            self._cache = key
            self._matches = key == (self.snapshot.seq, self.snapshot.is_circular)
        if sequence is None:
            reason = 'Original DNA tab unavailable. Return to it to navigate; the saved snapshot remains inspectable.'
        elif self._matches:
            reason = 'Current DNA and topology match the saved product. Navigation is available in the original tab.'
        else:
            reason = 'Current DNA or topology changed. Document navigation is blocked; this window shows the saved snapshot.'
        self.status.setText(reason)
        return self._matches and sequence is not None

    def refresh_status(self):
        matches = self.matches_current()
        selected = self.table.currentRow() in self.visible_rows()
        self.go.setEnabled(matches and selected)
        self.copy.setEnabled(selected)
        for button in (self.previous, self.next):
            button.setEnabled(bool(self.visible_rows()))

    def visible_rows(self):
        return [i for i in range(self.table.rowCount()) if not self.table.isRowHidden(i)]

    def apply_filter(self, *_):
        text=self.filter.text().strip().casefold()
        self.table.blockSignals(True)
        try:
            for index,row in enumerate(self.review['junctions']):
                searchable=' '.join((row['left'],row['right'],row['detail'])).casefold()
                self.table.setRowHidden(index,bool(text) and text not in searchable)
            visible=self.visible_rows()
            if self.table.currentRow() not in visible:
                if visible:self.table.selectRow(visible[0])
                else:
                    self.table.clearSelection();self.table.setCurrentCell(-1,-1)
        finally:self.table.blockSignals(False)
        self.filter_count.setText(f'{len(visible)} of {self.table.rowCount()} junctions')
        self.describe()

    def context(self, row=None):
        return junction_context(self.snapshot, self.table.currentRow() if row is None else row, self.flank.value())

    def describe(self, *_):
        self.refresh_status()
        self.preview.map.select_feature(None)
        if self.preview.viewer is not None:self.preview.viewer.canvas()._clear_annotation_selection()
        if self.table.currentRow() in self.visible_rows():
            context = self.context()
            self.details.setPlainText(context['text'])
            self.preview.focus_ranges(context['ranges'])
        else:
            self.details.setPlainText('No junctions match the filter. Clear the filter to see all saved boundaries.' if self.review['junctions'] else 'This saved product has no inter-fragment junctions.')
            self.preview.map.set_selection_parts([])
            if self.preview.viewer is not None:self.preview.viewer.canvas().select_range(0,0)

    def step(self, direction):
        rows=self.visible_rows()
        if rows:
            row = self.table.currentRow()
            index=rows.index(row) if row in rows else (-1 if direction>0 else 0)
            self.table.selectRow(rows[(index+direction)%len(rows)])

    def navigate(self):
        self.refresh_status()
        if self.go.isEnabled():
            self.position_requested.emit(self.context()['ranges'])

    def evidence(self, all_rows=False):
        self.refresh_status()
        rows = range(self.table.rowCount()) if all_rows else ([self.table.currentRow()] if self.table.currentRow() in self.visible_rows() else [])
        contexts = [self.context(row)['text'] for row in rows if 0 <= row < self.table.rowCount()]
        return 'Saved assembly junction review\n' + self.status.text() + '\n\n' + '\n\n'.join(contexts)

    def copy_evidence(self):
        if self.table.currentRow() in self.visible_rows():
            QApplication.clipboard().setText(self.evidence())

    def export(self):
        path, _ = QFileDialog.getSaveFileName(self, 'Export assembly junction review', 'assembly-junctions.txt', 'Text review (*.txt)')
        if not path:
            return
        try:
            from core.protein import _atomic_text
            _atomic_text(path, self.evidence(all_rows=True))
            self.export_status.setText('Review exported.')
        except OSError as error:
            self.export_status.setText('Could not export review: ' + str(error))
        self.export_status.show()
