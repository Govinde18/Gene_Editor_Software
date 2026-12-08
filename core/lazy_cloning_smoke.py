"""Packaged regression checks for on-demand cloning and source annotations."""
def run(window):
    original=window.current_tab()
    existing=[window._tabs.widget(i) for i in range(window._tabs.count())]
    try:return _run(window)
    finally:
        for index in range(window._tabs.count()-1,-1,-1):
            tab=window._tabs.widget(index)
            if not any(tab is item for item in existing):
                tab.core._set_dirty(False)
                window._close_tab(index)
        if window._tabs.indexOf(original)>=0:window._tabs.setCurrentWidget(original)

def _run(window):
    import random
    from unittest.mock import patch
    from PySide6.QtWidgets import QDialog, QComboBox
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    rng=random.Random(3636)
    dna=lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    tab=window.new_tab(sequence=Sequence(name='Generated lazy vector',seq=dna(420),topology='circular'))
    assert tab._cloning_panel is None
    panel=tab.cloning_panel
    assert not panel._methods.created()
    with patch('ui.main_window.QDialog.exec',return_value=QDialog.Rejected):
        window._show_cloning_tool(5)
    assert [i for i,_ in panel._methods.created()]==[5]
    assert panel._tabs.currentWidget() is panel._nebuilder
    checks=['DNA documents defer cloning construction and dedicated HiFi windows restore only their requested workspace']
    g=panel._gibson
    g._insert.text.setPlainText(dna(130));g._workflow.preview()
    product=g._workflow._product
    assert product is not None and g._workflow._current_preview()
    donor_dna=dna(150)
    donor=Sequence(name='Generated annotated donor',seq=donor_dna,features=[Feature(name='Donor marker',start=20,end=90)],primers=[Primer(name='Donor forward',sequence=donor_dna[5:25],start=5,end=25)])
    window.new_tab(sequence=donor)
    with patch.object(QComboBox,'showPopup'):g._insert.sources.showPopup()
    assert g._workflow._product is product and g._workflow._current_preview()
    index=next(i for i in range(g._insert.sources.count()) if g._insert.sources.itemData(i) is donor)
    g._insert._choose_source(index)
    assert g._workflow.previews[1].features.rowCount()==1 and g._workflow.previews[1].primers.rowCount()==1
    assert g._inserts.annotations()[0][0][0].name=='Donor marker'
    assert g._insert._source_sequence is not donor
    checks.append('new open donors refresh on demand and immediately populate copied feature and primer previews')
    g._workflow.preview();product=g._workflow._product
    preview=g._workflow.previews[0];preview.views.setCurrentIndex(1)
    tab.core._change('color','Generated display check',lambda s:s.dna_colors.append(dict(start=4,end=12,strand=0,color='#ff0000')))
    assert g._workflow._product is product and g._workflow._current_preview()
    assert preview.viewer.sequence.dna_colors==tab.core.sequence.dna_colors
    checks.append('display colors update the read-only source sequence without discarding a valid cloning product')
    tab.core._set_dirty(False)
    return checks
