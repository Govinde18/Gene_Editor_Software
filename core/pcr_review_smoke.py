"""Synthetic PCR product and responsive alignment checks in the packaged runtime."""
import random


def run(window):
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from core.primers import reverse_complement
    from core.engine import CoreEngine
    from ui.pcr_window import PCRWindow
    from ui.alignment_workspace import AlignmentWorkspace
    from PySide6.QtTest import QTest
    import time
    def wait(p):
        started=time.monotonic()
        while p._job.process is not None and time.monotonic()-started<25:QTest.qWait(30)
        assert p._job.process is None,p._status.text()
    checks=[];rng=random.Random(12012);dna=''.join(rng.choice('ACGT') for _ in range(240));dna=dna[:80]+dna[20:40]+dna[100:]
    core=CoreEngine();core.set_sequence(Sequence(name='Synthetic PCR review',seq=dna));p=PCRWindow(core,parent=window)
    try:
        p._fwd_seq.setText(dna[20:40]);p._rev_seq.setText(reverse_complement(dna[160:180]));p._run();wait(p)
        assert len(p._plans)==2 and p.result is None
        p._products.setCurrentIndex(1);assert p.result and p._amplicon_sequence().seq==dna[80:180]
        checks.append('repeated primer sites require explicit product selection')
        p.show();QApplication.processEvents();assert not p.grab().isNull()
        p._fwd_seq.setText('AAAAAA'+dna[20:40]);p._run();wait(p);assert p.result is None;p._products.setCurrentIndex(1)
        assert p.result.amplicon=='AAAAAA'+dna[80:180];assert p._amplicon_sequence().file_metadata['pcr_review']['forward']['start']==80
        checks.append('tailed PCR products retain selected-site provenance')
        workspace=p._workspace
        assert workspace.source.map.sequence is core.sequence and workspace.product.map.sequence.seq==p.result.amplicon
        workspace.product.views.setCurrentIndex(1);QApplication.processEvents()
        assert workspace.product.viewer.canvas().core is None and workspace.product.viewer.sequence.seq==p.result.amplicon
        workspace.product_name.setText('Reviewed PCR product');workspace.phosphates[0].setChecked(True);workspace.polymerase.setCurrentIndex(1)
        product=p._amplicon_sequence();assert product.name=='Reviewed PCR product' and product.chemistry['left_phosphate']=='yes' and product.chemistry['left_overhang']=='A' and len(product)==p.result.size
        checks.extend(['PCR workspace exposes annotated template and read-only product Map/Sequence/Features/Primers views',
                       'Named PCR products retain declared phosphorylation and 3′ end chemistry without duplicating duplex bases'])
        core.sequence.seq='A'+dna[1:];assert p._amplicon_sequence() is None
        assert workspace.product.map.sequence is None and not workspace.create.isEnabled()
        checks.append('changed PCR templates invalidate product output')
    finally:p.reject();p.deleteLater()
    a=AlignmentWorkspace(dict(format='gge-alignment',version=1,names=['one','two'],rows=['ACGT'*250]*2,molecule='DNA'),window)
    try:
        a.show();QApplication.processEvents();a.width_choice.setCurrentText('40');a.start.setValue(43);a.end.setValue(49);a.select_range();assert a.text.textCursor().selectedText()=='GTACGTA'
        a.width_choice.setCurrentText('120');assert a.text.textCursor().selectedText()=='GTACGTA';assert a.snapshot()['workspace']['block_columns']=='120'
        checks.append('alignment block reflow preserves selected columns and saved width')
    finally:a._close_approved=True;a.close();a.deleteLater()
    return checks
