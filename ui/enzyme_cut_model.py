"""Lazy read-only cut table for a bounded whole-document snapshot."""
from html import escape
from PySide6.QtCore import QAbstractTableModel, QModelIndex, Qt
from core.enzyme_review_export import validate_cut_rows


class EnzymeCutModel(QAbstractTableModel):
    def __init__(self, rows, length, parent=None):
        validate_cut_rows(rows,length)
        super().__init__(parent)
        self.rows=rows;self.length=length;self.visible=list(range(len(rows)))
        self.search_text=[(self.coordinate(cut)+' '+text).casefold() for cut,text in rows]

    def coordinate(self,cut):
        return f'before base {cut+1:,}' if cut<self.length else f'after base {self.length:,}'

    def rowCount(self,parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.visible)

    def columnCount(self,parent=QModelIndex()):
        return 0 if parent.isValid() else 2

    def data(self,index,role=Qt.DisplayRole):
        if not index.isValid() or not 0<=index.row()<len(self.visible) or not 0<=index.column()<2:return None
        if role not in (Qt.DisplayRole,Qt.ToolTipRole):return None
        cut,text=self.rows[self.visible[index.row()]]
        if index.column()==0:value=self.coordinate(cut)
        else:
            suffix=f' ({cut+1:,})' if cut<self.length else f' (after {self.length:,})'
            value=text[:-len(suffix)] if text.endswith(suffix) else text
        return '<qt>'+escape(value)+'</qt>' if role==Qt.ToolTipRole else value

    def headerData(self,section,orientation,role=Qt.DisplayRole):
        if role!=Qt.DisplayRole:return None
        if orientation==Qt.Horizontal:return ('Cut boundary','Enzymes')[section] if 0<=section<2 else None
        return str(section+1)

    def set_filter(self,terms):
        visible=[i for i,text in enumerate(self.search_text) if all(term in text for term in terms)]
        self.beginResetModel();self.visible=visible;self.endResetModel()
