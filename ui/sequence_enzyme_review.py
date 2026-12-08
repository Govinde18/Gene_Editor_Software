"""Read-only, searchable cut list for one sequence-display line."""
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QShortcut, QKeySequence
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QLabel,
    QTableWidget, QTableWidgetItem, QHeaderView, QPushButton, QApplication,
    QLineEdit, QCheckBox, QTableView, QComboBox, QFileDialog)

from datetime import datetime, timezone
from core.enzyme_review_export import validate_identity, validate_cut_rows, export_cut_review


class SequenceEnzymeReview(QDialog):
    cut_requested = Signal(int)

    def __init__(self, rows, length, start, end, parent=None, can_navigate=None, whole_document=False, source_info=None):
        rows=list(rows)
        validate_cut_rows(rows,length)
        identity=validate_identity(source_info,length)
        model=None
        if whole_document:
            from ui.enzyme_cut_model import EnzymeCutModel
            model=EnzymeCutModel(rows,length)
        super().__init__(parent)
        self.rows = rows
        self.source_info=identity;self.length=length;self.range_start=start;self.range_end=end
        self.captured_utc=datetime.now(timezone.utc).isoformat()
        self.model=model;self.whole_document=whole_document;self._filtering=False
        if model is not None:model.setParent(self)
        self.can_navigate = can_navigate or (lambda: True)
        self.setWindowTitle(f'Enzymes in Entire DNA ({length:,} bp)' if whole_document else f'Enzymes on bases {start+1:,}–{end:,}')
        self.resize(820, 610)
        layout = QVBoxLayout(self)
        heading = QLabel(('Selected enzyme-cut groups across the entire DNA, including omitted sequence labels. ' if whole_document else 'Displayed enzyme-cut groups on this DNA line, including omitted labels. ')+
            'This list is read only. Double-click a row or choose Go to Cut to navigate.')
        heading.setWordWrap(True)
        layout.addWidget(heading)
        self.source_label=QLabel()
        self.source_label.setTextFormat(Qt.PlainText)
        self.source_label.setText((identity['name'][:100]+f" · {length:,} bp · {identity['topology']}") if identity['sha256'] else 'Source details unavailable')
        self.source_label.setToolTip(identity['name']+'\nReference SHA-256: '+(identity['sha256'] or 'Not supplied'))
        layout.addWidget(self.source_label)
        filters = QHBoxLayout()
        self.filter = QLineEdit()
        self.filter.setPlaceholderText('Filter enzyme names or cut coordinates…')
        self.filter.setClearButtonEnabled(True)
        self.filter.setToolTip('All words must match the enzyme names or displayed coordinates. Copy All ignores the filter.')
        filters.addWidget(self.filter, 1)
        self.count = QLabel()
        filters.addWidget(self.count)
        layout.addLayout(filters)
        QShortcut(QKeySequence.Find, self, activated=self.filter.setFocus)
        self.table = QTableView() if whole_document else QTableWidget(len(self.rows), 2)
        if model is not None:self.table.setModel(model)
        else:self.table.setHorizontalHeaderLabels(['Cut boundary', 'Enzymes'])
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.setSelectionMode(QTableWidget.SingleSelection)
        if model is not None:self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.Fixed);self.table.setColumnWidth(0,170)
        else:self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self._search_text = []
        for i, (cut, text) in enumerate([] if whole_document else self.rows):
            coordinate = f'before base {cut+1:,}' if cut < length else f'after base {length:,}'
            suffix = f' ({cut+1:,})' if cut < length else f' (after {length:,})'
            names = text[:-len(suffix)] if text.endswith(suffix) else text
            self._search_text.append((coordinate+' '+text).casefold())
            for j, value in enumerate((coordinate, names)):
                item = QTableWidgetItem(value)
                item.setToolTip(value)
                self.table.setItem(i, j, item)
        layout.addWidget(self.table, 1)
        self.status = QLabel()
        self.status.setTextFormat(Qt.PlainText)
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        options = QHBoxLayout()
        self.previous = QPushButton('Previous')
        self.previous.clicked.connect(lambda: self.step(-1))
        self.next = QPushButton('Next')
        self.next.clicked.connect(lambda: self.step(1))
        options.addWidget(self.previous)
        options.addWidget(self.next)
        self.keep_open = QCheckBox('Keep list open after navigation')
        options.addWidget(self.keep_open)
        options.addStretch()
        layout.addLayout(options)
        exports=QHBoxLayout()
        exports.addWidget(QLabel('Export scope:'))
        self.export_scope=QComboBox()
        for label,value in [('All cut groups','all'),('Matching cut groups','matching'),('Selected cut group','selected')]:self.export_scope.addItem(label,value)
        exports.addWidget(self.export_scope)
        self.export_button=QPushButton('Export TSV…')
        self.export_button.clicked.connect(self.export_review)
        self.export_scope.currentIndexChanged.connect(self.refresh_status)
        exports.addWidget(self.export_button);exports.addStretch()
        layout.addLayout(exports)
        self.export_status=QLabel();self.export_status.setTextFormat(Qt.PlainText);self.export_status.setWordWrap(True);self.export_status.hide()
        layout.addWidget(self.export_status)
        buttons = QHBoxLayout()
        self.go = QPushButton('Go to Cut')
        self.go.clicked.connect(self.navigate)
        buttons.addWidget(self.go)
        self.copy_selected = QPushButton('Copy Selected')
        self.copy_selected.clicked.connect(self.copy_selection)
        buttons.addWidget(self.copy_selected)
        self.copy_all = QPushButton('Copy All')
        self.copy_all.setToolTip('Copy all cut groups in this list, including filtered-out rows.')
        self.copy_all.clicked.connect(self.copy_list)
        buttons.addWidget(self.copy_all)
        buttons.addStretch()
        close = QPushButton('Close')
        close.clicked.connect(self.reject)
        buttons.addWidget(close)
        layout.addLayout(buttons)
        if model is not None:
            self.table.doubleClicked.connect(lambda *_:self.navigate())
            self.table.selectionModel().currentRowChanged.connect(lambda *_:self.refresh_status())
        else:
            self.table.cellDoubleClicked.connect(lambda *_: self.navigate())
            self.table.itemSelectionChanged.connect(self.refresh_status)
        self.filter.textChanged.connect(self.apply_filter)
        self.apply_filter()

    def visible_rows(self):
        if self.model is not None:return self.model.visible
        return [i for i in range(self.table.rowCount()) if not self.table.isRowHidden(i)]

    def selected_row(self):
        if self.model is None:return self.table.currentRow()
        row=self.table.currentIndex().row()
        return self.model.visible[row] if 0<=row<len(self.model.visible) else -1

    def select_row(self,row):
        if self.model is None:self.table.selectRow(row)
        else:
            position=self.model.visible.index(row);self.table.selectRow(position)
            self.table.scrollTo(self.model.index(position,0))

    def source_matches(self):
        try:
            return bool(self.can_navigate())
        except (RuntimeError, ReferenceError):
            return False

    def refresh_status(self):
        if self._filtering:return False
        matches = self.source_matches()
        visible = self.visible_rows()
        selected = self.selected_row() in visible
        self.go.setEnabled(matches and selected)
        self.copy_selected.setEnabled(selected)
        self.copy_all.setEnabled(bool(self.rows))
        self.export_button.setEnabled(bool(self.export_rows()))
        self.previous.setEnabled(bool(visible))
        self.next.setEnabled(bool(visible))
        if not matches:
            self.status.setText('The source DNA changed or is unavailable. Navigation is blocked; copies retain the opened list.')
        elif not self.rows:
            self.status.setText('No selected top-strand cuts in this DNA.' if self.whole_document else 'No displayed top-strand cuts on this DNA line. Choose other enzymes or another line.')
        elif not visible:
            self.status.setText('No cuts match the filter. Clear the filter to see the complete list.')
        else:
            self.status.setText('Current source matches this list. Select a cut to navigate.')
        return matches and selected

    def apply_filter(self, *_):
        terms = self.filter.text().casefold().split()
        selected=self.selected_row();self._filtering=True
        self.table.blockSignals(True)
        try:
            if self.model is not None:self.model.set_filter(terms)
            else:
                for i, text in enumerate(self._search_text):
                    self.table.setRowHidden(i, not all(term in text for term in terms))
            visible = self.visible_rows()
            if selected in visible:self.select_row(selected)
            else:
                if visible:
                    self.select_row(visible[0])
                else:
                    self.table.clearSelection()
                    if self.model is None:self.table.setCurrentCell(-1, -1)
        finally:
            self.table.blockSignals(False)
            self._filtering=False
        self.count.setText(f'{len(visible):,} of {len(self.rows):,} cuts')
        self.refresh_status()

    def step(self, direction):
        visible = self.visible_rows()
        if visible:
            row = self.selected_row()
            index = visible.index(row) if row in visible else (-1 if direction > 0 else 0)
            self.select_row(visible[(index+direction) % len(visible)])

    def navigate(self):
        if not self.refresh_status():
            return
        row = self.selected_row()
        self.cut_requested.emit(self.rows[row][0])
        if self.keep_open.isChecked():
            coordinate=self.model.coordinate(self.rows[row][0]) if self.model is not None else self.table.item(row,0).text()
            self.status.setText('At the cut '+coordinate+'. The list remains open.')
        else:
            self.accept()

    def evidence(self, selected_only=False):
        self.refresh_status()
        if selected_only:
            row = self.selected_row()
            rows = [self.rows[row]] if row in self.visible_rows() else []
        else:
            rows = self.rows
        status = 'Current source matches this list.' if self.source_matches() else 'Source changed or unavailable; these are the cut groups from the opened list.'
        scope = 'Selected cut group' if selected_only else 'All cut groups (list filter does not limit this copy)'
        return self.windowTitle()+'\n'+self.source_evidence()+'\n'+status+'\n'+scope+'\n'+'\n'.join(text for _, text in rows)

    def copy_selection(self):
        if self.selected_row() in self.visible_rows():
            QApplication.clipboard().setText(self.evidence(selected_only=True))

    def copy_list(self):
        QApplication.clipboard().setText(self.evidence())

    def source_evidence(self):
        info=self.source_info
        return (f"Source: {info['name'] or 'Not supplied'}\nLength: {self.length:,} bp; topology: {info['topology']}"
                f"\nReference SHA-256: {info['sha256'] or 'Not supplied'}\nCaptured UTC: {self.captured_utc}")

    def export_rows(self):
        scope=self.export_scope.currentData()
        if scope=='all':return self.rows
        if scope=='matching':return [self.rows[i] for i in self.visible_rows()]
        row=self.selected_row()
        return [self.rows[row]] if row in self.visible_rows() else []

    def export_review(self):
        rows=self.export_rows();scope=self.export_scope.currentData();filter_text=self.filter.text()
        if not rows:return
        path,_=QFileDialog.getSaveFileName(self,'Export enzyme cut review','enzyme-cuts.tsv','Tab-separated review (*.tsv)')
        if not path:return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            count=export_cut_review(path,rows,self.source_info,self.range_start,self.range_end,
                'entire_dna' if self.whole_document else 'current_line',scope,filter_text,self.source_matches(),self.captured_utc)
            self.export_status.setText(f'Exported {count:,} cut groups ({scope}) to {path}.')
        except (OSError,ValueError) as exc:
            self.export_status.setText('Export failed: '+str(exc))
        finally:
            QApplication.restoreOverrideCursor()
            self.export_status.show();self.refresh_status()
