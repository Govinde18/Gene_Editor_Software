"""Packaged generated-primer site review, snapshot/copy and explicit search scope."""
def run(window):
    from types import SimpleNamespace
    from PySide6.QtCore import Qt,QTimer
    from PySide6.QtWidgets import QApplication,QPushButton
    from PySide6.QtTest import QTest
    from core.primers import reverse_complement
    from core.designed_binding_review import review_designed_binding
    from ui.cloning_primer_dialog import CloningPrimerDialog
    p='ACGTTGCAAGTCCTGA';checks=[]
    for strand in (1,-1):
        anneal=p if strand>0 else reverse_complement(p);primer=SimpleNamespace(name='Generated designed primer',sequence='GGATCC'+anneal,overlap_region='GGATCC',annealing_region=anneal,tm_annealing=60.,tm_full=70.)
        template=p+'CCCCCCCC'+p;dialog=CloningPrimerDialog(primer,'Prepared template',template,strand,window);dialog.setWindowFlag(Qt.Window,True);dialog.show();QTest.qWait(20);selection=dialog.binding.map._selection;errors=[];seen=[]
        def inspect():
            inspector=QApplication.activeModalWidget()
            try:
                assert inspector is not None and inspector.binding_review.matching_sites==2
                site=inspector.binding_review.sites[inspector.binding_index];assert site.coordinates==((0,16,1) if strand>0 else (len(template)-16,len(template),-1))
                assert 'all 16 planned annealing bases' in inspector.notice.text()
                button=next(b for b in inspector.findChildren(QPushButton) if b.text()=='Copy Primer (5′→3′)');QTest.mouseClick(button,Qt.LeftButton);QTest.qWait(20);assert QApplication.clipboard().text()=='GGATCC'+anneal;seen.append(True)
            except Exception as error:errors.append(str(error))
            finally:
                if inspector is not None:inspector.reject()
        try:
            primer.sequence='A'*22;QTimer.singleShot(0,inspect);dialog.review_binding_sites();assert seen and not errors,errors
            assert dialog.binding.map._selection==selection and dialog.evidence['tail']=='GGATCC'
        finally:dialog.close();dialog.deleteLater()
    checks.append('designed forward/reverse primers open alternate-site review at the planned prepared-template end, with exact captured ordered-oligo copying')
    checks.append('site review uses the immutable design snapshot and leaves planned tail/annealing partition and graphical binding selection unchanged')
    primer=SimpleNamespace(name='Limit control',sequence='GGATCC'+'A'*16,overlap_region='GGATCC',annealing_region='A'*16,tm_annealing=60.,tm_full=70.);e=review_designed_binding(primer,'Repetitive','A'*6000,1);assert e.binding.matching_sites==0 and not e.binding.sites[0].calculated and 'unavailable' in e.binding.status.lower()
    checks.append('strict full-annealing, no-mismatch, prepared-linear scope reports excessive candidates as unavailable rather than claiming uniqueness')
    from core.common_features import default_library
    from core.feature_library import FeatureLibrary
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from core.detected_feature_repair import review_coding_orders,apply_coding_orders
    template=next(t for t in default_library().templates if t['name']=='6xHis affinity tag');text=reverse_complement('T'*20+template['sequence']+'T'*20);source=Sequence(seq=text[30:]+text[:30],topology='circular');f=next(f for f in FeatureLibrary([template]).detect(source) if f.strand==-1);f.parts=f.parts[::-1];source.features=[f];core=CoreEngine();core.set_sequence(source);review=review_coding_orders(source,FeatureLibrary([template]));source.features=[f.copy()]
    try:apply_coding_orders(core,review,[0]);raise AssertionError('equal replacement must invalidate reviewed identity')
    except ValueError:pass
    assert not core.can_undo
    checks.append('an equal-valued replacement annotation invalidates the reviewed feature identity before any correction or history entry')
    return checks
