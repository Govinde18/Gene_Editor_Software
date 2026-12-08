"""Frozen vector-primer controls exercise, generated source only."""
def run(window):
    import copy,random
    from PySide6.QtCore import QCoreApplication,QEvent
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer,reverse_complement as rc
    from ui.cloning_panel import GibsonTab
    rng=random.Random(7207);dna=lambda n:''.join(rng.choices('ACGT',k=n))
    source=Sequence(name='Generated inline vector',seq=dna(600),topology='circular',features=[Feature(name='Marker',type='CDS',start=200,end=350)])
    source.primers=[Primer(name='Vector.FOR',sequence=source.seq[100:120]),Primer(name='Vector.REV',sequence=rc(source.seq[480:500]))]
    before=copy.deepcopy(source.to_dict());core=CoreEngine();core.set_sequence(source);tool=GibsonTab(core,lambda:None,parent=window)
    try:
        tool.refresh();tool._overlap_tm.setValue(20);panel=tool.gibson.vector_controls;panel.choose_mode(0)
        for i in range(2):panel.choices[i].setCurrentIndex(i+1);panel.choose_primer(i,i+1)
        panel.phosphates[0].setChecked(True);panel.review();backbone=panel.prepared()
        assert backbone.seq==source.seq[100:500] and backbone.chemistry['left_phosphate']=='yes'
        assert any(f.label=='Marker' for f in backbone.features)
        payload=dna(80);tool._insert.text.setPlainText(backbone.seq[-20:]+payload+backbone.seq[:20]);tool._insert.gibson_pcr.setChecked(False);tool._workflow.preview()
        assert tool._workflow._product.seq==backbone.seq+payload and len(tool._workflow._product)==480
        assert not tool.gibson.plan.components[0].pcr and source.to_dict()==before
        tool._workflow.tabs.setCurrentIndex(0);assert tool._workflow.name.parentWidget() is tool.gibson.fragment_controls.product_footer
        saved=panel.values();panel.choose_mode(1);assert not panel.isEnabled();panel.choose_mode(0);assert panel.values()==saved
        return ['Inline vector saved primers amplify the selected 400 bp region with annotations and declared phosphorylation',
                'Inline vector PCR is used once in Gibson: a 480 bp product retains each overlap once and leaves the source unchanged',
                'Vector PCR/restriction mode switching retains oligos and shares the lower-right assembly footer']
    finally:
        panel.timer.stop();tool.gibson.fragment_controls.timer.stop();tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
