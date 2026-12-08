"""Packaged primer disclosure, selection, visibility and identity checks."""
def run(window):
    import copy
    from PySide6.QtCore import Qt
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.primers import Primer
    from ui.primer_panel import PrimerPanel
    first=Primer(name='Generated identical primer',sequence='ACGT'*5,start=4,end=24)
    second=copy.deepcopy(first);core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*40,primers=[first,second]))
    panel=PrimerPanel(core,parent=window)
    try:
        panel.refresh();browser=panel.my_primers;tree=browser._table
        assert not browser._checked() and tree.isAnimated()
        assert first.sequence in tree.topLevelItem(0).child(0).text(0)
        tree.item(1,0).setCheckState(Qt.Checked)
        assert browser._checked()==[second] and first.visible and second.visible and not core.can_undo
        from shiboken6 import isValid
        from PySide6.QtWidgets import QApplication
        emitting=tree.topLevelItem(1);browser._on_click(1,8)
        assert isValid(emitting) and first.visible and not second.visible
        QApplication.processEvents()
        core.undo();assert all(p.visible for p in core.sequence.primers) and not core.can_undo
        checks=['primer disclosure contains the ordered oligo and action selections remain separate from undoable map visibility']
        target=core.sequence.primers[1];unchanged=core.sequence.primers[0];edited=copy.deepcopy(target);edited.name='Edited second'
        core.update_primer(target,edited);assert core.sequence.primers[0] is unchanged and core.sequence.primers[1].name=='Edited second'
        core.undo();target=core.sequence.primers[1];unchanged=core.sequence.primers[0];core.remove_primer(target)
        assert len(core.sequence.primers)==1 and core.sequence.primers[0] is unchanged
        checks.append('editing and deletion of equal primer records target the chosen identity and Undo restores both')
        return checks
    finally:panel.close();panel.deleteLater()
