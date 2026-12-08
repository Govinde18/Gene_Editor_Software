"""Packaged primer browser presentation and stored-temperature integrity."""
def run(window):
    import copy
    from PySide6.QtCore import Qt,QPoint
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.primers import Primer
    from core.oligo_properties import oligo_properties
    from ui.primer_panel import PrimerPanel
    primers=[Primer(name='Second',sequence='TTGGGACGTTGCAAGTCCTGA',start=10,end=26,tm=99),Primer(name='First',sequence='ACGTACGTACGT',start=35,end=47,strand=-1,tm=0)]
    core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*40,primers=primers));before=copy.deepcopy(core.sequence.to_dict());history=len(core.history)
    panel=PrimerPanel(core,parent=window)
    try:
        panel.resize(1000,650);panel.refresh();panel.show();QApplication.processEvents();browser=panel.my_primers
        assert browser._table.item(0,4).text()==f'{oligo_properties(primers[0].sequence).tm:.1f}'
        assert 'Full oligo Tm' in browser._table.headerItem().text(4)
        assert core.sequence.to_dict()==before and len(core.history)==history
        checks=['primer browser computes full ordered-oligo temperatures separately from imported binding Tm without rewriting saved or missing values']
        browser._table.item(0,0).setCheckState(Qt.Checked);browser._filter.setText('First');browser._set_matching_checks(True)
        assert [p.name for p in browser._checked()]==['Second','First']
        browser._sort_by(1);assert [p.name for p in browser._checked()]==['Second','First']
        browser._set_matching_checks(False);assert not browser._checked()
        browser._filter.clear();assert core.sequence.to_dict()==before
        assert browser._actions_button.menu() is not None and browser._options_button.menu() is not None
        checks.append('compact primer Actions/Options retain filtering-aware checks and original PCR pairing order without changing visibility or annotations')
        tree=browser._table;tree.collapseAll();QApplication.processEvents()
        rect=tree.visualItemRect(tree.topLevelItem(0));point=QPoint(rect.left()-8,rect.center().y())
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,Qt.AltModifier,point)
        assert all(tree.topLevelItem(i).isExpanded() for i in range(tree.topLevelItemCount()))
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,Qt.AltModifier,point)
        assert all(not tree.topLevelItem(i).isExpanded() for i in range(tree.topLevelItemCount()))
        assert core.sequence.to_dict()==before and len(core.history)==history
        checks.append('Alt-clicking the native disclosure expands/collapses all primer records without editing their sequence, stored Tm or visibility')
        return checks
    finally:panel.close();panel.deleteLater()
