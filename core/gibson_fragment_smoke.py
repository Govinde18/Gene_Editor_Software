"""Packaged exercise of the inline Gibson fragment-primer controls."""
def run(window):
    import random,copy
    from PySide6.QtCore import Qt,QCoreApplication,QEvent
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from core.primers import Primer,reverse_complement
    from core.features import Feature
    from ui.cloning_panel import GibsonTab
    rng=random.Random(7107);dna=lambda n:''.join(rng.choices('ACGT',k=n))
    vector=Sequence(name='Generated backbone',seq=dna(400),topology='linear')
    template=Sequence(name='Generated donor',seq=dna(100),features=[Feature(name='Reporter',type='CDS',start=10,end=80)])
    template.primers=[Primer(name='Donor.F',sequence=vector.seq[-20:]+template.seq[:20]),Primer(name='Donor.R',sequence=reverse_complement(vector.seq[:20])+reverse_complement(template.seq[-20:]))]
    before=copy.deepcopy(template.to_dict());core=CoreEngine();core.set_sequence(vector)
    tool=GibsonTab(core,lambda:None,parent=window)
    try:
        tool.refresh();tool._lin_mode.setCurrentIndex(4);tool._overlap_tm.setValue(20)
        e=tool._insert;e.text.setPlainText(template.seq);e._source_sequence=template;e.source_changed.emit()
        panel=tool.gibson.fragment_controls
        for i in range(2):panel.choices[i].setCurrentIndex(i+1);panel.choose_primer(i,i+1)
        panel.phosphates[0].setChecked(True);panel.review();assert '140 bp' in panel.status.text()
        tool._workflow.preview();assert tool._workflow._product.seq==vector.seq+template.seq
        assert not tool.gibson.plan.components[1].pcr
        assert tool.gibson.plan.components[1].source.chemistry['left_phosphate']=='yes'
        tool._workflow.tabs.setCurrentIndex(1)
        assert tool._workflow.name.parentWidget() is panel.product_footer
        preview=tool._workflow.previews[1]
        assert preview.views.tabText(2)=='Enzymes' and preview.views.tabText(3).startswith('Features') and preview.views.tabText(4).startswith('Primers')
        preview.views.setCurrentWidget(panel.enzyme_page);panel.refresh_enzymes()
        tool._workflow.tabs.setCurrentIndex(2);assert tool._workflow.name.parentWidget() is not panel.product_footer
        saved=panel.values();tool._inserts.add();tool._inserts.list.setCurrentRow(0);assert panel.values()==saved
        assert template.to_dict()==before
        return ['Gibson fragment saved primers produce literal PCR DNA with both tails, annotations and phosphorylation',
                'Gibson custom-primer assembly consumes each 20 bp overlap once (500 bp product)',
                'Compact Fragment footer, Enzymes tab and per-fragment primer persistence work in the packaged app']
    finally:
        panel.timer.stop();tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
