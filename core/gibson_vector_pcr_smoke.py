"""Frozen check of primer-defined vector preparation without another PCR."""
def run(window):
    import copy,random
    from PySide6.QtCore import QCoreApplication,QEvent
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from core.compatibility import content_fingerprint
    from ui.cloning_panel import GibsonTab
    rng=random.Random(704);dna=lambda n:''.join(rng.choices('ACGT',k=n))
    source=Sequence(name='Generated vector PCR source',seq=dna(600),topology='circular');before=copy.deepcopy(source.to_dict())
    core=CoreEngine();core.set_sequence(source);tool=GibsonTab(core,lambda:None,parent=window)
    try:
        tool.refresh();backbone=source.seq[100:500];payload=dna(80)
        tool.gibson.vector_preparation.setCurrentIndex(1)
        tool._lin_mode.setCurrentIndex(3);tool._replace_start.setValue(201);tool._replace_end.setValue(260)
        tool._insert.text.setPlainText(payload);tool._overlap_tm.setValue(20);tool._workflow.preview()
        assert tool._workflow._product.seq==source.seq[:200]+payload+source.seq[260:]
        assert len(tool.gibson.plan.primers)==4
        product=Sequence(name='Reviewed vector PCR',seq=backbone,topology='linear');product.file_metadata['pcr_review']={'generated_check':True}
        tool.gibson.use_vector_pcr_product(product,content_fingerprint(source))
        assert tool._lin_mode.currentIndex()==4 and tool._preparation.currentIndex()==0
        assert tool.gibson.source().file_metadata['pcr_review']==product.file_metadata['pcr_review']
        tool._insert.text.setPlainText(backbone[-20:]+payload+backbone[:20]);tool._insert.gibson_pcr.setChecked(False);tool._overlap_tm.setValue(20);tool._workflow.preview()
        assert tool._workflow._product is not None,tool._result.toPlainText()
        assert tool._workflow._product.seq==backbone+payload and not tool.gibson.plan.primers
        assert source.to_dict()==before
        return ['Vector-tab PCR selection designs both vector and insert primer pairs for the selected replacement region','Reviewed vector PCR selects the exact linear product and retains primer-binding evidence without re-preparation','Primer-tailed vector and insert overlaps are consumed once; source DNA remains unchanged']
    finally:tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
