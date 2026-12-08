"""Review modified DNA/protein documents before saving or navigating."""
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,
    QTableWidgetItem,QHeaderView,QAbstractItemView,QPushButton,QDialogButtonBox)
from PySide6.QtCore import Qt


class ModifiedDocumentsDialog(QDialog):
    def __init__(self,documents,parent=None):
        super().__init__(parent)
        self.documents=documents;self.target=None
        self.setWindowTitle("Unsaved Documents");self.resize(850,400)
        layout=QVBoxLayout(self)
        label=QLabel("Choose documents to save. Double-click a row to review that document first.\nNew documents will ask where to save; canceling a save stops the remaining saves.")
        label.setWordWrap(True);layout.addWidget(label)
        self.table=QTableWidget(len(documents),4)
        self.table.setHorizontalHeaderLabels(["Save","Document","Type","File"])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers);self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(3,QHeaderView.Stretch)
        for row,widget in enumerate(documents):
            if hasattr(widget,"core"):
                name=widget.core.display_name;kind="DNA";path=widget.core.file_path
            elif getattr(widget,'_trace_document',False):name=widget.trace.name;kind='Sanger trace';path=widget.path
            elif getattr(widget,'_alignment_document',False):name=widget.data.get('name','Alignment');kind='Alignment';path=widget.document.path
            else:name=widget.document.record.name;kind='RNA' if getattr(widget,'_rna_document',False) else "Protein";path=widget.document.path
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsUserCheckable|Qt.ItemIsEnabled)
            check.setCheckState(Qt.Checked);self.table.setItem(row,0,check)
            for column,text in enumerate((name,kind,path or "Not saved yet"),1):
                item=QTableWidgetItem(text);item.setToolTip(text);self.table.setItem(row,column,item)
        self.table.cellDoubleClicked.connect(self._review_row);layout.addWidget(self.table)
        buttons=QDialogButtonBox(QDialogButtonBox.Save|QDialogButtonBox.Cancel)
        self.save_button=buttons.button(QDialogButtonBox.Save);self.save_button.setText("Save Selected")
        buttons.accepted.connect(self.accept);buttons.rejected.connect(self.reject);layout.addWidget(buttons)
        self.table.itemChanged.connect(lambda _:self.save_button.setEnabled(bool(self.selected_documents())))

    def selected_documents(self):
        return [widget for row,widget in enumerate(self.documents) if self.table.item(row,0).checkState()==Qt.Checked]

    def accept(self):
        if self.selected_documents():super().accept()

    def _review_row(self,row,column):
        if 0<=row<len(self.documents):self.target=self.documents[row];self.done(2)
