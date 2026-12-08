"""Compact primer records with native animated disclosure and table-style access.

The small cell adapter keeps existing record actions independent of tree child rows.
Children are plain items, so expanded details do not allocate per-primer widgets.
"""
from PySide6.QtCore import Qt,Signal
from PySide6.QtWidgets import QTreeWidget,QTreeWidgetItem
from pathlib import Path

class _Cell:
    def __init__(self,tree,row,column):self.tree=tree;self.r=row;self.c=column
    def row(self):return self.r
    def column(self):return self.c
    def text(self):return self.tree.topLevelItem(self.r).text(self.c)
    def setText(self,value):self.tree.topLevelItem(self.r).setText(self.c,value)
    def data(self,role):return self.tree.topLevelItem(self.r).data(self.c,role)
    def setData(self,role,value):self.tree.topLevelItem(self.r).setData(self.c,role,value)
    def checkState(self):return self.tree.topLevelItem(self.r).checkState(self.c)
    def setCheckState(self,state):self.tree.topLevelItem(self.r).setCheckState(self.c,state)
    def setForeground(self,value):self.tree.topLevelItem(self.r).setForeground(self.c,value)
    def setToolTip(self,value):self.tree.topLevelItem(self.r).setToolTip(self.c,value)

class PrimerRecordTree(QTreeWidget):
    visibility_key_requested=Signal(int)
    cellClicked=Signal(int,int)
    cellDoubleClicked=Signal(int,int)
    currentCellChanged=Signal()
    cellItemChanged=Signal(object)
    def __init__(self,columns,parent=None):
        super().__init__(parent);self.setColumnCount(columns)
        from ui import motion
        self.setAnimated(not motion.reduced());motion.subscribe(self._on_motion_changed)
        self.setIndentation(16);self.setUniformRowHeights(False)
        self.setExpandsOnDoubleClick(False)
        from ui import theme
        theme.subscribe(self._apply_disclosure_theme);self._apply_disclosure_theme()
        self.itemClicked.connect(lambda item,col:self.cellClicked.emit(self._row(item),col))
        self.itemDoubleClicked.connect(lambda item,col:self.cellDoubleClicked.emit(self._row(item),col) if item.parent() is None else None)
        self.currentItemChanged.connect(lambda *_:self.currentCellChanged.emit())
        self.itemChanged.connect(self._changed)
    def _apply_disclosure_theme(self):
        from ui import theme
        base=Path(__file__).resolve().parents[1]/'assets/ui';palette='dark' if theme.is_dark() else 'light'
        closed=(base/f'feature-chevron-closed-{palette}.svg').as_posix()
        opened=(base/f'feature-chevron-open-{palette}.svg').as_posix()
        self.setStyleSheet(f'QTreeWidget::branch:has-children:closed {{ image: url("{closed}"); }} QTreeWidget::branch:has-children:open {{ image: url("{opened}"); }}')
    def mousePressEvent(self,event):
        # Alt-click the disclosure, never the checkbox or record body.
        if event.button()==Qt.LeftButton and event.modifiers() & Qt.AltModifier:
            item=self.itemAt(event.position().toPoint())
            if item is not None and item.parent() is None and item.childCount():
                rect=self.visualItemRect(item);x=event.position().x()
                if rect.left()-self.indentation()<=x<rect.left():
                    expand=not item.isExpanded()
                    if expand:self.expandAll()
                    else:self.collapseAll()
                    event.accept();return
        super().mousePressEvent(event)

    def keyPressEvent(self,event):
        if self.currentColumn()==getattr(self,'visibility_column',None) and event.key() in (Qt.Key_Space,Qt.Key_Return,Qt.Key_Enter):
            self.visibility_key_requested.emit(self.currentRow());event.accept();return
        super().keyPressEvent(event)

    def _on_motion_changed(self):
        from ui import motion
        self.setAnimated(not motion.reduced())
    def _row(self,item):
        if item is None:return -1
        return self.indexOfTopLevelItem(item.parent() or item)
    def _changed(self,item,col):
        if item.parent() is None:self.cellItemChanged.emit(_Cell(self,self.indexOfTopLevelItem(item),col))
    def rowCount(self):return self.topLevelItemCount()
    def currentRow(self):return self._row(self.currentItem())
    def horizontalHeader(self):return self.header()
    def setHorizontalHeaderLabels(self,labels):self.setHeaderLabels(labels)
    def setRowCount(self,count):
        if count!=0:raise ValueError('Clear and insert primer records explicitly.')
        self.clear()
    def insertRow(self,row):self.insertTopLevelItem(row,QTreeWidgetItem())
    def setItem(self,row,col,value):
        item=self.topLevelItem(row);item.setText(col,value.text());item.setFont(col,value.font())
        item.setForeground(col,value.foreground());item.setTextAlignment(col,value.textAlignment())
        item.setToolTip(col,value.toolTip())
        for role in (Qt.DecorationRole,Qt.AccessibleTextRole):
            if value.data(role) is not None:item.setData(col,role,value.data(role))
        if value.data(Qt.CheckStateRole) is not None:
            item.setFlags(item.flags()|Qt.ItemIsUserCheckable);item.setCheckState(col,value.checkState())
    def item(self,row,col):return _Cell(self,row,col)
    def isRowHidden(self,row):return self.topLevelItem(row).isHidden()
    def setRowHidden(self,row,hidden):self.topLevelItem(row).setHidden(hidden)
    def setCurrentCell(self,row,col):self.setCurrentItem(self.topLevelItem(row) if row>=0 else None,max(0,col))
    def selectRow(self,row):self.topLevelItem(row).setSelected(True)
    def add_details(self,row,text,font):
        parent=self.topLevelItem(row);child=QTreeWidgetItem(parent,[text]);child.setFirstColumnSpanned(True);child.setFont(0,font)
        child.setFlags(Qt.ItemIsEnabled|Qt.ItemIsSelectable)
