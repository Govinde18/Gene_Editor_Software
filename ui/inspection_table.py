"""Read-only annotation tables with explicit keyboard inspection/navigation."""
from PySide6.QtCore import Qt,QEvent,Signal
from PySide6.QtWidgets import QTableWidget


class InspectionTable(QTableWidget):
    inspect_requested=Signal(int)
    row_navigated=Signal(int)

    def selected_record_row(self):
        rows=self.selectionModel().selectedRows()
        row=rows[0].row() if len(rows)==1 else -1
        return row if row>=0 and not self.isRowHidden(row) else -1

    def event(self,event):
        if event.type()==QEvent.ShortcutOverride and event.key() in (Qt.Key_Return,Qt.Key_Enter) and event.modifiers() in (Qt.NoModifier,Qt.KeypadModifier):
            event.accept();return True
        return super().event(event)

    def keyPressEvent(self,event):
        if event.key() in (Qt.Key_Return,Qt.Key_Enter) and event.modifiers() in (Qt.NoModifier,Qt.KeypadModifier):
            row=self.selected_record_row()
            if row>=0:self.inspect_requested.emit(row)
            event.accept();return
        previous=self.selected_record_row()
        super().keyPressEvent(event)
        row=self.selected_record_row()
        if event.key() in (Qt.Key_Up,Qt.Key_Down,Qt.Key_Home,Qt.Key_End,Qt.Key_PageUp,Qt.Key_PageDown) and row>=0 and row!=previous and row==self.currentRow():
            self.row_navigated.emit(row)
