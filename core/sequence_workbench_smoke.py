"""Packaged sequence navigation and compact primer rows on generated DNA."""
def run(window):
    import copy,random
    from PySide6.QtCore import QTimer,QPoint,QCoreApplication,QEvent
    from PySide6.QtWidgets import QApplication,QDialog,QDialogButtonBox,QLineEdit
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.primers import Primer
    from ui.sequence_viewer import SequenceViewer
    rng=random.Random(7308);dna=''.join(rng.choices('ACGT',k=6000));source=Sequence(name='Generated sequence workbench',seq=dna,topology='circular',primers=[Primer(name='Bound primer',sequence=dna[20:40],start=20,end=40)])
    before=copy.deepcopy(source.to_dict());v=SequenceViewer(parent=window);v.resize(1050,650);v.set_sequence(source);v.show();QApplication.processEvents();c=v.canvas()
    try:
        assert not c._group_bases and v._searchbar.isHidden() and c._ruler.width()==c.viewport().width()
        assert c.primer_levels(c._display_primers[0])==1
        v.select_range(0,100);assert 'GC' in v._sel_label.text()
        v._act_grouped.setChecked(True);assert c._group_bases and c.selected_ranges()==[(0,100)]
        v._act_grouped.setChecked(False)
        failures=[]
        def select():
            dialog=QApplication.activeModalWidget()
            try:
                assert dialog is not None and dialog.windowTitle()=='Select Range'
                dialog.findChild(QLineEdit).setText('5991–12');dialog.findChild(QDialogButtonBox).accepted.emit()
            except Exception as error:
                failures.append(str(error))
                if dialog is not None:dialog.reject()
        QTimer.singleShot(80,select);v.select_coordinates();assert not failures,failures
        assert c.selected_ranges()==[(5990,6000),(0,12)] and 'across origin' in v._sel_label.text()
        c.set_caret(0);c._anchor=0;c._dragging=True;old=c.verticalScrollBar().value();c._edge_scroll.track(QPoint(c._left,c.viewport().height()+40));QTest.qWait(130)
        assert c.verticalScrollBar().value()>old;c._edge_scroll.stop();c._dragging=False
        v.focus_find();assert not v._searchbar.isHidden();v._searchbar.hide()
        assert source.to_dict()==before
        return ['Sequence workbench uses a full-width continuous layout, persistent ruler and on-demand Find',
                'Coordinate selection supports circular-origin ranges with GC feedback and unchanged source DNA',
                'Held-edge selection continues scrolling without additional pointer movement and can be stopped',
                'Fully matching primer tracks use compact rows while grouping changes preserve the selected DNA']
    finally:
        c._edge_scroll.stop();v.close();v.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
