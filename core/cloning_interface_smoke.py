"""Generated-data packaged checks for the shared cloning interface."""
import random,copy


def run(window):
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from core.features import Feature
    checks=[];rng=random.Random(16016);dna=''.join(rng.choice('ACGT') for _ in range(600));tab=window.current_tab();tab.core.set_sequence(Sequence(name='Synthetic cloning UI',seq=dna,topology='circular',features=[Feature(name='Synthetic CDS',type='CDS',start=60,end=180)]));panel=tab.cloning_panel;panel.refresh()
    for index,tool in enumerate(panel._methods):
        panel._method_choice.setCurrentIndex(index);assert panel._tabs.currentWidget() is tool
        preview=tool._workflow.previews[0];preview.views.setCurrentIndex(1);QApplication.processEvents();assert preview.viewer is not None and preview.viewer.core is None
    checks.append('all eight cloning methods use linked read-only Map/Sequence preview workspaces')
    panel._method_choice.setCurrentIndex(0);g=panel._gibson;before=copy.deepcopy(tab.core.sequence.to_dict());v=g._workflow.previews[0].viewer;v.canvas().select_range(20,40);assert (g._replace_start.value(),g._replace_end.value())==(21,40);assert tab.core.sequence.to_dict()==before
    g._lin_mode.setCurrentIndex(0);g._lin_pos.setValue(1);g._insert.text.setPlainText('ATGC'*40);g._workflow.preview();assert g._workflow.assemble_button.isEnabled(),g._result.toPlainText()
    product=g._workflow._product;preview=g._workflow.previews[-1];preview.views.setCurrentIndex(1);QApplication.processEvents();preview.viewer.canvas().select_range(5,25);preview.viewer._find.setText('ATG');assert g._workflow._product is product and g._workflow.assemble_button.isEnabled()
    checks.append('sequence selection sets cloning coordinates while product inspection preserves the assembly preview')
    assert len(window._cloning_menus)==8 and window._actions_menu.actions()[0].text()=='Restriction and Insertion Cloning'
    assert next(a for a in window._actions_menu.actions() if a.text()=='PCR…').shortcut().toString()=='Ctrl+D'
    checks.append('cloning action families and familiar PCR shortcut are available in the packaged menu')
    tab.core._set_dirty(False)
    return checks
