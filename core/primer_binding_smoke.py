"""Packaged primer-site browsing and immutable evidence checks."""
def run(window):
    import copy
    from PySide6.QtWidgets import QApplication,QPushButton
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.primers import Primer,reverse_complement
    from core.primer_binding_review import binding_review,site_text
    from ui.annotation_inspector import AnnotationInspector
    from ui.primer_panel import PrimerEditDialog
    oligo='ACGTTGCAAGTCCTGA';primer=Primer(name='Generated repeat primer',sequence=oligo,start=4,end=20)
    source=Sequence(name='Generated site review',seq='TTTT'+oligo+'CCCCC'+reverse_complement(oligo)+'GGGGG'+oligo+'TTTT',topology='linear',primers=[primer],hybridization={'enabled':True,'min_match':16,'min_tm':0.0})
    before=copy.deepcopy(source.to_dict());dialog=AnnotationInspector.for_primer(source,primer,(25,41,-1),window)
    try:
        dialog.show();QTest.qWait(20);assert dialog.binding_index==1 and len(dialog.binding_review.sites)==3
        assert dialog.reference_text==reverse_complement(oligo) and 'Saved primary site: 5–20' in dialog.details.toPlainText()
        QTest.mouseClick(dialog.site_next,Qt.LeftButton);assert dialog.binding_index==2 and not dialog.site_next.isEnabled()
        QTest.mouseClick(dialog.site_previous,Qt.LeftButton);assert dialog.binding_index==1
        QTest.qWait(30)  # Allow native font/scrollbar layout to settle before the next click.
        copy_button=next(b for b in dialog.findChildren(QPushButton) if b.text()=='Copy Reference DNA');clicked=[];copy_button.clicked.connect(lambda:clicked.append(True));QTest.mouseClick(copy_button,Qt.LeftButton)
        assert clicked,'native copy button must receive the click'
        assert dialog.reference_text==reverse_complement(oligo),'displayed reference must follow the selected site'
        QTest.qWait(30)
        assert QApplication.clipboard().text()==reverse_complement(oligo),'reference-copy button must copy the displayed top-strand DNA'
        assert source.to_dict()==before,'site browsing must not edit source metadata'
        source.seq='C'*len(source);primer.sequence='A'*16;dialog.show_binding_site(0)
        assert dialog.oligo_text==oligo and dialog.reference_text==oligo
    finally:dialog.close();dialog.deleteLater()
    checks=['binding-site browser opens at the clicked reverse site and previous/next plus exact reference copying preserve the saved primary annotation','primer-site evidence is an independent immutable snapshot after later source DNA and oligo changes']
    primer=Primer(sequence=oligo);source=Sequence(seq=oligo[8:]+'CCCCCCCC'+oligo[:8],topology='circular',primers=[primer],hybridization={'enabled':True,'min_match':16,'min_tm':0.0})
    review=binding_review(source,primer);site=next(x for x in review.sites if x.end>len(source));assert site.oriented==oligo and 'across origin' in site_text(review,review.sites.index(site))
    primer=Primer(sequence=oligo+'GGGGTT');source=Sequence(seq='CCCC'+oligo+'AAAACCCC',topology='linear',primers=[primer],hybridization={'enabled':True,'min_match':16,'min_tm':0.0,'show_5prime':True,'min_5prime':16})
    review=binding_review(source,primer);assert len(review.sites)==1 and review.sites[0].suffix=='GGGGTT' and 'does not establish primer extension' in site_text(review,0)
    checks.append('origin-spanning sites retain complete oriented reference, while 5′-only matches explicitly warn about the unmatched 3′ end')
    editor=PrimerEditDialog(primer,window,sequence=source)
    try:
        assert editor._binding_button.isEnabled();editor._seq.setText('T'+primer.sequence[1:]);assert not editor._binding_button.isEnabled();editor._seq.setText(primer.sequence);assert editor._binding_button.isEnabled()
        source.hybridization['enabled']=False;review=binding_review(source,primer);assert not review.sites and 'display is off' in review.status
    finally:editor.close();editor.deleteLater()
    checks.append('saved primer review is disabled after oligo edits; browsing does not silently enable hybridization or invent missing sites')
    return checks
