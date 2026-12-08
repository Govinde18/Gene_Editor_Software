"""Packaged background PCR comparison and product-evidence checks."""
import time,random


def run(window):
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from core.primers import reverse_complement
    from core.workspace_state import reference_hash
    from ui.pcr_window import PCRWindow
    checks=[];rng=random.Random(15015);dna=''.join(rng.choice('ACGT') for _ in range(240));dna=dna[:80]+dna[20:40]+dna[100:]
    core=CoreEngine();core.set_sequence(Sequence(name='Synthetic product comparison',seq=dna,topology='linear'));w=PCRWindow(core,parent=window)
    def wait():
        started=time.monotonic()
        while w._job.process is not None and time.monotonic()-started<25:QTest.qWait(30)
        assert w._job.process is None,w._status.text()
    try:
        w.show();w._fwd_seq.setText('AAAAAA'+dna[20:40]);w._rev_seq.setText(reverse_complement(dna[160:180]));w._run();assert w._job.process is not None;wait()
        assert w._product_table.rowCount()==2 and w.result is None;w._product_table.selectRow(1);assert w.result.f_start==20 and w._products.currentIndex()==2
        checks.append('packaged background PCR comparison requires explicit repeated-site selection')
        product=w._amplicon_sequence();evidence=product.file_metadata['pcr_review'];assert evidence['binding_evidence'][0]['prefix']=='AAAAAA' and evidence['product_sha256']==reference_hash(product.seq)
        assert 'Oriented reference' in w._evidence.toPlainText() and 'Oriented reference' in product.comments;checks.append('selected PCR binding segments and product hash are retained in native evidence')
        core.sequence.seq=dna[:115]+'N'+dna[116:];w._run();wait();w._products.setCurrentIndex(1);assert w.result.gc is None and w.result.tm is None and w._curves.melt()==[]
        w._run();w._cancel_search();assert w._job.process is None and w.result is None;checks.append('ambiguous PCR products have no inferred melt curve and pending searches can be cancelled')
    finally:w.reject();w.deleteLater()
    return checks
