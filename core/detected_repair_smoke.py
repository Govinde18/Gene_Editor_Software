"""Packaged explicit historical detection repair, stale guard and Undo evidence."""
def run(window):
    import copy,tempfile
    from pathlib import Path
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from core.common_features import default_library
    from core.feature_library import FeatureLibrary
    from core.sequence import Sequence
    from core.primers import reverse_complement,Primer
    from core.engine import CoreEngine
    from core.detected_feature_repair import review_coding_orders,apply_coding_orders
    from smart_tools.translation_exceptions import translated_codons
    from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
    library=default_library();t=next(t for t in library.templates if t['name']=='6xHis affinity tag');text=reverse_complement('T'*20+t['sequence']+'T'*20);source=Sequence(name='Generated historical order',seq=text[30:]+text[:30],topology='circular');f=next(f for f in FeatureLibrary([t]).detect(source) if f.strand==-1);f.parts=f.parts[::-1];source.features=[f];source.primers=[Primer(name='Retained ordered primer',sequence=source.seq[15:31],start=15,end=31)];core=CoreEngine();core.set_sequence(source);before=copy.deepcopy(source.to_dict())
    review=review_coding_orders(source,library);assert len(review.proposals)==1 and review.proposals[0].protein_before=='SSSPSS' and review.proposals[0].protein_after=='HHHHHH' and source.to_dict()==before
    checks=['historical exact origin detections produce independent, full-template DNA/frame-verified coding-order proposals without changing the source']
    dialog=DetectedFeatureRepairDialog(core,library,window);dialog.setWindowFlag(Qt.Window,True)
    try:
        dialog.show();QTest.qWait(20)
        for preview,protein in [(dialog.before,'SSSPSS'),(dialog.after,'HHHHHH')]:
            preview.views.setCurrentIndex(1);QTest.qWait(20);model=preview.viewer.sequence;assert ''.join(aa for aa,pos in translated_codons(model,model.features[0]))==protein and preview.viewer.core is None
        assert source.to_dict()==before
        checks.append('saved and proposed Map/Sequence review snapshots show different verified coding order while leaving the original document untouched')
        QTest.mouseClick(dialog.apply_button,Qt.LeftButton);assert dialog.applied_count==1 and source.features[0].parts==[[0,8],[48,58]]
        expected=copy.deepcopy(before);expected['features'][0]['parts']=[[0,8],[48,58]];assert source.to_dict()==expected;core.undo();assert source.to_dict()==before;core.redo();assert source.to_dict()==expected
        checks.append('explicit checked Apply changes only the selected parts, retains ordered primers and DNA, and exact Undo/redo restores both annotation states')
    finally:dialog.close();dialog.deleteLater()
    stale=review_coding_orders(source,library);assert not stale.proposals
    core.undo();stale=review_coding_orders(source,library);source.features[0].qualifiers['codon_start']='2';unchanged=copy.deepcopy(source.to_dict())
    try:apply_coding_orders(core,stale,[0]);raise AssertionError('stale review must reject Apply')
    except ValueError:pass
    assert source.to_dict()==unchanged;source.features[0].qualifiers['codon_start']='1';source.features[0].qualifiers['gge_translation_review']='Existing uncertainty';assert not review_coding_orders(source,library).proposals;source.features[0].qualifiers.pop('gge_translation_review')
    checks.append('in-place qualifier edits reject stale Apply and existing translation-review markers never receive an automatic repair')
    apply_coding_orders(core,review_coding_orders(source,library),[0])
    with tempfile.TemporaryDirectory() as folder:
        for suffix in ('.gge','.dna','.gb'):
            path=str(Path(folder)/('repaired'+suffix));core.save(path);reader=CoreEngine();reader.load_file(path);assert reader.sequence.features[0].parts==[[0,8],[48,58]] and ''.join(aa for aa,pos in translated_codons(reader.sequence,reader.sequence.features[0]))=='HHHHHH'
    checks.append('corrected saved annotations reopen with their exact coding order and computed protein in GGE, DNA and GenBank')
    from ui.map_widget import MapCanvas
    canvas=MapCanvas();canvas.resize(900,650);canvas.set_sequence(source);canvas.show();QTest.qWait(20)
    try:
        cx,cy,r=canvas._geometry();point=canvas._polar(cx,cy,r-12,canvas._bp_to_angle(2,len(source)));assert canvas._feature_at(point) is source.features[0];canvas.set_display(features=False);canvas.grab();assert canvas._feature_at(point) is None
    finally:canvas.close();canvas.deleteLater()
    checks.append('hiding map feature tracks also disables their invisible hit targets')
    return checks
