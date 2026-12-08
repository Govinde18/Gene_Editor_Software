"""Review a collection before creating independent unsaved documents."""
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,
    QTableWidgetItem,QHeaderView,QAbstractItemView,QDialogButtonBox,QPushButton)
from PySide6.QtCore import Qt


class CollectionImportDialog(QDialog):
    def __init__(self,sequences,parent=None):
        super().__init__(parent)
        self.sequences=sequences
        self.setWindowTitle("Import Multiple Sequences");self.resize(720,440)
        layout=QVBoxLayout(self)
        hint=QLabel("Select records to open as separate unsaved documents. Save each document to its own file.\nOpen up to 20 records at once; the source collection is preserved.")
        hint.setWordWrap(True);layout.addWidget(hint)
        self.table=QTableWidget(len(sequences),6)
        self.table.setHorizontalHeaderLabels(["Open","Name","Bases","Topology","Features","Description"])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(5,QHeaderView.Stretch)
        for row,sequence in enumerate(sequences):
            item=QTableWidgetItem();item.setFlags(Qt.ItemIsUserCheckable|Qt.ItemIsEnabled)
            item.setCheckState(Qt.Checked if row<20 else Qt.Unchecked)
            self.table.setItem(row,0,item)
            for column,text in enumerate((sequence.name,f"{len(sequence):,}",sequence.topology,str(len(sequence.features)),sequence.description),1):
                self.table.setItem(row,column,QTableWidgetItem(text))
        layout.addWidget(self.table)
        controls=QHBoxLayout()
        for title,state in (("Select First 20",True),("Clear Selection",False)):
            button=QPushButton(title);button.clicked.connect(lambda checked=False,state=state:self._select(state));controls.addWidget(button)
        controls.addStretch();layout.addLayout(controls)
        self.summary=QLabel();layout.addWidget(self.summary)
        buttons=QDialogButtonBox(QDialogButtonBox.Open|QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject)
        self.open_button=buttons.button(QDialogButtonBox.Open)
        layout.addWidget(buttons)
        self.table.itemChanged.connect(self._update_summary);self._update_summary()

    def selected_sequences(self):
        return [sequence for row,sequence in enumerate(self.sequences)
                if self.table.item(row,0).checkState()==Qt.Checked]

    def _select(self,state):
        self.table.blockSignals(True)
        for row in range(len(self.sequences)):
            self.table.item(row,0).setCheckState(Qt.Checked if state and row<20 else Qt.Unchecked)
        self.table.blockSignals(False);self._update_summary()

    def _update_summary(self):
        selected=self.selected_sequences()
        self.summary.setText(f"{len(selected)} / {len(self.sequences)} records selected · {sum(map(len,selected)):,} bases"+
                             (" · Select at most 20 records" if len(selected)>20 else ""))
        self.open_button.setEnabled(0<len(selected)<=20)

    def accept(self):
        if 0<len(self.selected_sequences())<=20:super().accept()
