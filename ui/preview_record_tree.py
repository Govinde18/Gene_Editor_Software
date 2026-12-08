"""Read-only expandable cloning records with explicit inspection and Copy keys."""
from PySide6.QtCore import Qt,QEvent,Signal
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import QTreeWidgetItem
from ui.feature_record_tree import FeatureRecordTree
from ui.primer_record_tree import PrimerRecordTree

class _ReviewKeys:
    _copy_enabled=False
    _review_expanding_all=False
    def expandAll(self):
        before=getattr(self,'before_expand_all',None)
        if before is not None and not before():return
        self._review_expanding_all=True
        try:super().expandAll()
        finally:self._review_expanding_all=False
    def selected_record_row(self):
        items=self.selectedItems()
        if len(items)!=1:return -1
        item=items[0].parent() or items[0];row=self.indexOfTopLevelItem(item)
        return row if row>=0 and not self.isRowHidden(row) else -1
    def selectRow(self,row):
        self.clearSelection();item=self.topLevelItem(row)
        if item is not None:self.setCurrentItem(item);item.setSelected(True)
    def event(self,event):
        if event.type()==QEvent.ShortcutOverride:
            if event.key() in (Qt.Key_Return,Qt.Key_Enter) and event.modifiers() in (Qt.NoModifier,Qt.KeypadModifier) or self._copy_enabled and event.matches(QKeySequence.Copy):
                event.accept();return True
        return super().event(event)
    def keyPressEvent(self,event):
        if self._copy_enabled and event.matches(QKeySequence.Copy):self.copy_requested.emit();event.accept();return
        if event.key() in (Qt.Key_Return,Qt.Key_Enter) and event.modifiers() in (Qt.NoModifier,Qt.KeypadModifier):
            row=self.selected_record_row()
            if row>=0:self.inspect_requested.emit(row)
            event.accept();return
        if event.key() in (Qt.Key_Up,Qt.Key_Down) and event.modifiers() in (Qt.NoModifier,Qt.KeypadModifier):
            previous=self.selected_record_row();step=1 if event.key()==Qt.Key_Down else -1
            row=previous+step if previous>=0 else (0 if step==1 else self.rowCount()-1)
            while 0<=row<self.rowCount() and self.isRowHidden(row):row+=step
            if 0<=row<self.rowCount():
                self.selectRow(row);self.scrollToItem(self.topLevelItem(row));self.row_navigated.emit(row)
            event.accept();return
        previous=self.selected_record_row();super().keyPressEvent(event);row=self.selected_record_row()
        if event.key() in (Qt.Key_Up,Qt.Key_Down,Qt.Key_Home,Qt.Key_End,Qt.Key_PageUp,Qt.Key_PageDown) and row>=0 and row!=previous:
            self.row_navigated.emit(row)

class PreviewFeatureTree(_ReviewKeys,FeatureRecordTree):
    inspect_requested=Signal(int)
    row_navigated=Signal(int)
    def __init__(self,parent=None):
        super().__init__(parent);self.setColumnHidden(6,True);self.header().setStretchLastSection(False)
        self.setAccessibleName('Read-only cloning features with expandable details')
        self.setAccessibleDescription('Disclosure reviews feature information. Enter opens full read-only details. Arrow keys follow visible features on the map.')

class PreviewPrimerItem(QTreeWidgetItem):
    def __lt__(self,other):
        tree=self.treeWidget();column=tree.sortColumn() if tree is not None else 0
        if column in (2,3,6):
            def number(item):
                try:return float(item.data(3,Qt.UserRole+1)) if column==3 else float(item.text(column))
                except (ValueError,TypeError):return float('inf')
            return number(self)<number(other)
        if column==5:return str(self.data(5,Qt.UserRole+1) or '')<str(other.data(5,Qt.UserRole+1) or '')
        return self.text(column).casefold()<other.text(column).casefold()

class PreviewPrimerTree(_ReviewKeys,PrimerRecordTree):
    inspect_requested=Signal(int)
    row_navigated=Signal(int)
    copy_requested=Signal()
    _copy_enabled=True
    def __init__(self,parent=None):
        super().__init__(7,parent)
        self.setHeaderLabels(['Primer','Sequence (5′→3′)','Length','Binding site','Direction','Color','Full oligo Tm'])
        self.setColumnHidden(1,True)
        header=self.header()
        header.setStretchLastSection(False)
        for visual,logical in enumerate((0,2,5,3,4,6,1)):header.moveSection(header.visualIndex(logical),visual)
        self.setAccessibleName('Read-only cloning primers with expandable details')
        self.setAccessibleDescription('Disclosure reviews the ordered sequence. Enter opens full read-only details. Copy copies the complete ordered primer, including tails.')
