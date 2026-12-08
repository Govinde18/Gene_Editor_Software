"""Packaged exact ordered-primer Copy in sorted/filterable cloning previews."""
def run(window):
    import copy
    from PySide6.QtCore import Qt
    from PySide6.QtGui import QAction,QKeySequence
    from PySide6.QtWidgets import QApplication,QWidget,QVBoxLayout
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.primers import Primer,reverse_complement
    from ui.cloning_preview import CloningPreview
    def clipboard_ready(expected):
        # Windows clipboard ownership and window activation are asynchronous.
        # Wait for the precondition/result rather than reading another window's
        # previous contents in the same event turn.
        for _ in range(100):
            if QApplication.clipboard().text()==expected:return
            QTest.qWait(20)
        assert QApplication.clipboard().text()==expected
    root=QWidget(window);root.setWindowFlag(Qt.Window,True);root.resize(1100,700);layout=QVBoxLayout(root);preview=CloningPreview(coordinate_input=False);layout.addWidget(preview);text='ACGTTGCAAGTCCTGA'*8
    source=Sequence(seq=text,topology='linear',primers=[Primer(name='Same name',sequence='GGATCC'+text[5:21],start=5,end=21),Primer(name='Same name',sequence='CCGG'+reverse_complement(text[40:56]),start=40,end=56,strand=-1),Primer(name='Unbound',sequence='TTAACCGGTTAA')]);before=copy.deepcopy(source.to_dict());preview.map.set_sequence(source);preview.sync_source();preview.views.setCurrentIndex(3);root.show();QTest.qWait(30)
    def select(index):
        row=next(row for row in range(preview.primers.rowCount()) if preview.primers.item(row,0).data(Qt.UserRole)==index);preview.primers.selectRow(row)
    try:
        root.activateWindow();assert QTest.qWaitForWindowActive(root)
        select(1);QTest.mouseClick(preview.copy_primer_button,Qt.LeftButton);clipboard_ready(source.primers[1].sequence);assert QApplication.clipboard().text()==source.primers[1].sequence and source.to_dict()==before
        checks=['cloning preview Copy Primer preserves the exact reverse ordered oligo and 5-prime tail without modifying the source']
        fallthrough=[];action=QAction(root);action.setShortcut(QKeySequence.Copy);action.triggered.connect(lambda:fallthrough.append(True));root.addAction(action);preview.primers.sortItems(2,Qt.DescendingOrder);preview.primer_filter.setText('CCGG');select(1);preview.primers.setFocus();QTest.keyClick(preview.primers,Qt.Key_C,Qt.ControlModifier);clipboard_ready(source.primers[1].sequence)
        assert QApplication.clipboard().text()==source.primers[1].sequence and not fallthrough
        preview.primer_filter.setText('Same');preview.primer_filter.selectAll();preview.primer_filter.setFocus();QTest.keyClick(preview.primer_filter,Qt.Key_C,Qt.ControlModifier);clipboard_ready('Same');assert QApplication.clipboard().text()=='Same'
        checks.append('table Ctrl+C copies the original selected record despite sorting/filtering/duplicate names and does not trigger parent DNA Copy; filter text keeps normal Copy')
        preview.primer_filter.clear();select(1);QApplication.clipboard().setText('sentinel');clipboard_ready('sentinel');source.primers[1].sequence='AAAA'+source.primers[1].sequence;preview._copy_primer_row();assert QApplication.clipboard().text()=='sentinel' and not preview.copy_primer_button.isEnabled()
        select(2);preview._copy_primer_row();assert QApplication.clipboard().text()==source.primers[2].sequence;preview.primer_filter.setText('absent');assert not preview.copy_primer_button.isEnabled()
        checks.append('stale source records reject Copy and require reselection; unbound primers copy stored oligos while hidden/no-row selections disable the button')
        return checks
    finally:root.close();root.deleteLater()
