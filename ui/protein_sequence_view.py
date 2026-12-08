"""Read-only protein selection, including exact disjoint domain residues."""
from PySide6.QtCore import Signal
from PySide6.QtWidgets import QPlainTextEdit,QTextEdit,QApplication,QMenu
from PySide6.QtGui import QTextCursor,QColor,QKeySequence
import ui.theme as theme


class ProteinSequenceView(QPlainTextEdit):
    parts_selected=Signal()
    def __init__(self):
        super().__init__();self._parts=[];self._setting_parts=False
        self.selectionChanged.connect(self._clear_on_selection)
    def _clear_on_selection(self):
        if not self._setting_parts:self.clear_segment_selection()
    def clear_segment_selection(self):
        self._parts=[];self.setExtraSelections([])
    def selection_ranges(self):
        if self._parts:return [list(p) for p in self._parts]
        cursor=self.textCursor()
        return [[cursor.selectionStart(),cursor.selectionEnd()]] if cursor.hasSelection() else []
    def select_parts(self,parts):
        if not parts or len(parts)>100 or any(not 0<=a<b<=len(self.toPlainText()) for a,b in parts):raise ValueError('Invalid protein residue selection')
        self._setting_parts=True
        try:
            self._parts=[list(p) for p in parts] if len(parts)>1 else []
            cursor=self.textCursor();cursor.setPosition(parts[0][0]);cursor.setPosition(parts[0][1],QTextCursor.KeepAnchor);self.setTextCursor(cursor)
            extra=[]
            for a,b in parts[1:]:
                item=QTextEdit.ExtraSelection();item.cursor=QTextCursor(self.document());item.cursor.setPosition(a);item.cursor.setPosition(b,QTextCursor.KeepAnchor)
                item.format.setBackground(QColor(theme.c('selection')));item.format.setForeground(QColor(theme.c('text')));extra.append(item)
            self.setExtraSelections(extra);self.ensureCursorVisible()
        finally:self._setting_parts=False
        self.parts_selected.emit()
    def selected_sequence(self):
        text=self.toPlainText()
        return ''.join(text[a:b] for a,b in self.selection_ranges())
    def copy(self):
        if self._parts:QApplication.clipboard().setText(self.selected_sequence())
        else:super().copy()
    def keyPressEvent(self,event):
        if event.matches(QKeySequence.Copy):self.copy();event.accept();return
        super().keyPressEvent(event)
    def contextMenuEvent(self,event):
        menu=QMenu(self);copy=menu.addAction('Copy Selected Residues',self.copy);copy.setEnabled(bool(self.selection_ranges()));menu.addAction('Select All',self.selectAll);menu.exec(event.globalPos());menu.deleteLater()
