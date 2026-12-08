"""Packaged checks for accidental changes while scrolling cloning settings."""
def run(window):
    import copy,random
    from PySide6.QtCore import Qt,QPoint,QPointF
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QApplication
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from ui.cloning_panel import CloningPanel
    from ui.homology_options_dialog import HomologyOptionsDialog
    rng=random.Random(56056);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
    core=CoreEngine();core.set_sequence(Sequence(seq=dna(400),topology='circular'))
    panel=CloningPanel(core,parent=window)
    def wheel(control):
        point=control.rect().center()
        event=QWheelEvent(QPointF(point),QPointF(control.mapToGlobal(point)),QPoint(),QPoint(0,-120),Qt.NoButton,Qt.NoModifier,Qt.NoScrollPhase,False)
        QApplication.sendEvent(control,event)
    try:
        g=panel._gibson;g._insert.text.setPlainText(dna(130));g._workflow.preview()
        product=g._workflow._product;assert product is not None
        before=copy.deepcopy(core.sequence.to_dict());overlap=g._overlap.value()
        assert not g._overlap.hasFocus();wheel(g._overlap);wheel(panel._method_choice)
        assert g._overlap.value()==overlap and g._workflow._product is product and g._workflow.assemble_button.isEnabled()
        assert panel._method_choice.currentIndex()==0 and core.sequence.to_dict()==before
        checks=['unfocused cloning overlap and method fields ignore accidental wheel changes and retain the ready product']
        dialog=HomologyOptionsDialog(g,panel)
        try:
            dialog.custom_lengths.setChecked(True);draft=dialog.values()
            wheel(dialog.controls['_tm']);wheel(dialog.junctions.cellWidget(0,1))
            assert dialog.values()==draft and g._workflow._product is product
        finally:dialog.close();dialog.deleteLater()
        checks.append('draft primer temperature and per-junction fields preserve values under unfocused wheel input')
        return checks
    finally:panel.close();panel.deleteLater()
