"""Focus-aware commands and a summary generated from installed menu actions."""
from PySide6.QtWidgets import (QApplication, QLineEdit, QTextEdit, QPlainTextEdit,
    QDialog, QVBoxLayout, QTableWidget, QTableWidgetItem, QHeaderView,
    QAbstractItemView, QDialogButtonBox)
from PySide6.QtGui import QKeySequence


def focused_canvas(window):
    widget = QApplication.focusWidget()
    while widget is not None and widget is not window:
        if hasattr(widget, 'copy_selection') and hasattr(widget, 'selected_ranges'):
            return widget
        widget = widget.parentWidget()
    # Other workspaces must never accidentally edit/copy the hidden source DNA.
    return window.current_viewer().canvas() if window.current_tab().nav_index() in (0, 1) else None


def focused_context(window, kind):
    from ui.cloning_preview import CloningPreview
    from ui.cloning_workflow import CloningWorkflow
    cls = CloningPreview if kind == 'preview' else CloningWorkflow
    widget = QApplication.focusWidget()
    while widget is not None and widget is not window:
        if isinstance(widget, cls):return widget
        if kind=='preview' and isinstance(widget,CloningWorkflow):
            index=widget.tabs.currentIndex()
            return widget.previews[index] if 0<=index<len(widget.previews) else None
        widget = widget.parentWidget()
    return None


def editing_command(window, command):
    widget = QApplication.focusWidget()
    if isinstance(widget, (QLineEdit, QTextEdit, QPlainTextEdit)):
        method = getattr(widget, {'select_all': 'selectAll'}.get(command, command), None)
        if callable(method):method()
        return
    primer_table=window.current_tab().primer_panel.my_primers._table
    if widget is primer_table or (widget is not None and primer_table.isAncestorOf(widget)):
        if command=='copy':window.current_tab().primer_panel.my_primers._copy_selected()
        elif command=='select_all':primer_table.selectAll()
        elif command in ('undo','redo'):getattr(window.core,command)()
        return
    table=widget
    while table is not None and table is not window:
        if isinstance(table,QAbstractItemView):
            if command=='copy':
                if hasattr(table,'copy_requested'):table.copy_requested.emit()
                else:
                    rows={}
                    for index in table.selectedIndexes():
                        if hasattr(table,'isColumnHidden') and table.isColumnHidden(index.column()):continue
                        try:hidden=table.isRowHidden(index.row()) if hasattr(table,'isRowHidden') else False
                        except TypeError:hidden=table.isRowHidden(index.row(),index.parent())
                        if not hidden:rows.setdefault(index.row(),{})[index.column()]=str(index.data() or '')
                    text='\n'.join('\t'.join(values[col] for col in sorted(values)) for _,values in sorted(rows.items()))
                    if text:QApplication.clipboard().setText(text)
            elif command=='select_all':table.selectAll()
            elif command in ('undo','redo'):getattr(window.core,command)()
            return
        table=table.parentWidget()
    if command in ('undo', 'redo'):
        getattr(window.core, command)();return
    canvas = focused_canvas(window)
    if canvas is None:return
    if command in ('copy', 'select_all', 'copy_reverse_complement'):
        getattr(canvas, {'copy': 'copy_selection'}.get(command, command))();return
    if command == 'cut':
        if canvas.core is window.core:window._cut_selection()
        elif canvas.is_edit_mode() and not canvas.annotation_edit_blocked():
            canvas.copy_selection();canvas.delete_selection()
        return
    if command in ('paste', 'paste_reverse_complement'):
        if canvas.core is not window.core or window.core.sequence is None:return  # read-only / no document
        tab = window.current_tab();tab.set_nav(1)
        if canvas.annotation_edit_blocked():return
        text = QApplication.clipboard().text()
        if not tab.seq_viewer.is_edit_mode():
            tab.seq_viewer.review_bases(text,reverse=command=='paste_reverse_complement');return
        if command == 'paste_reverse_complement':
            from core.sequence import normalize_dna, COMPLEMENT
            try:text = normalize_dna(text).translate(COMPLEMENT)[::-1]
            except ValueError:
                window._status.showMessage('Paste only DNA bases. Open FASTA or sequence files using File → Open.', 6000);return
        canvas.paste_text(text)


def menu_shortcuts(window):
    # Read registered leaf actions rather than manufacturing temporary wrappers
    # for QMenu.menuAction(): disposing those can invalidate Qt-owned menus.
    actions=list(window._shortcut_commands)
    actions.extend([('Window → Next Document',window._next_document),('Window → Previous Document',window._previous_document)])
    return [(path,', '.join(k.toString(QKeySequence.NativeText) for k in action.shortcuts()))
            for path,action in actions if action.shortcuts()]


class KeyboardShortcutsDialog(QDialog):
    def __init__(self, window):
        super().__init__(window)
        self.setWindowTitle('Keyboard Shortcuts');self.resize(850, 600)
        layout = QVBoxLayout(self)
        self.find = QLineEdit();self.find.setPlaceholderText('Find a command or shortcut…');self.find.setClearButtonEnabled(True);layout.addWidget(self.find)
        self.table = QTableWidget(0, 2);self.table.setHorizontalHeaderLabels(['Command / Menu', 'Shortcut'])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        self.table.setAlternatingRowColors(True);layout.addWidget(self.table)
        self.rows = menu_shortcuts(window) + [
            ('Sequence: next / previous search match', 'F3 / Shift+F3; Enter / Shift+Enter in Find'),
            ('Sequence: close Find bar', 'Escape in Find'),
            ('Sequence: move / extend selection by 3 bases', 'Alt+← / Alt+→; Alt+Shift+← / Alt+Shift+→'),
            ('Sequence: change bases per line by 1', 'Ctrl+↑ / Ctrl+↓'),
            ('Text fields and primer tables', 'Standard text and local table shortcuts retain focus priority'),
            ('Cloning: previous / next construct or select construct', 'Ctrl+Shift+[ / Ctrl+Shift+]; Ctrl+Shift+1…9'),
            ('Open documents: choose numbered document outside cloning', 'Ctrl+Shift+1…9'),
            ('Cloning preview: Map / Sequence / Features / Primers', 'Ctrl+1 / Ctrl+2 / Ctrl+4 / Ctrl+5; Ctrl+[ / Ctrl+]'),
            ('Cloning feature / primer table: inspect selected annotation', 'Enter; arrow keys browse visible rows and select the matching map region'),
            ('Primer duplex: select / copy ordered primer bases', 'Ctrl+A / Ctrl+C; Shift+arrows; Home / End; Escape clears selection'),
        ]
        self.table.setRowCount(len(self.rows))
        for row, values in enumerate(self.rows):
            for col, value in enumerate(values):self.table.setItem(row, col, QTableWidgetItem(value))
        self.find.textChanged.connect(self.filter_rows)
        buttons = QDialogButtonBox(QDialogButtonBox.Close);buttons.rejected.connect(self.reject);layout.addWidget(buttons)

    def filter_rows(self, text):
        for row, values in enumerate(self.rows):self.table.setRowHidden(row, text.casefold() not in ' '.join(values).casefold())
