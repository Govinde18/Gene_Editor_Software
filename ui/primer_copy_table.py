"""Copy a selected primer record without falling through to document DNA Copy."""
from PySide6.QtCore import Qt,QEvent,Signal
from PySide6.QtGui import QKeySequence
from ui.inspection_table import InspectionTable


class PrimerCopyTable(InspectionTable):
    copy_requested=Signal()

    def event(self,event):
        if event.type()==QEvent.ShortcutOverride and event.matches(QKeySequence.Copy):
            event.accept();return True
        return super().event(event)

    def keyPressEvent(self,event):
        if event.matches(QKeySequence.Copy):
            self.copy_requested.emit();event.accept();return
        super().keyPressEvent(event)
