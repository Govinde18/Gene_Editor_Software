"""Packaged common-feature detection and annotated Gibson review checks."""
def run(window):
    from pathlib import Path
    import sys,random
    from Bio import SeqIO
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.common_features import default_library,starter_library
    from core.sequence import Sequence
    from ui.feature_library_dialog import FeatureLibraryDialog
    from ui.main_window import NAV_CLONE
    checks=[];library=default_library();assert len(library.templates)==102
    assert {'lacI','aph','egfp','lacZ-alpha','pMB1 origin (pUC variant)'}<={t['name'] for t in library.templates}
    checks.append('built-in common-feature search starts with a populated independent library and suppresses redundant aliases')
    root=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]));record=SeqIO.read(root/'third_party/common_features/L09137.2.gb','genbank')
    found={f.name:f for f in library.detect(Sequence(seq=str(record.seq),topology='circular'))}
    assert (found['lacZ-alpha'].start,found['lacZ-alpha'].end,found['lacZ-alpha'].strand)==(145,469,-1)
    assert (found['pMB1 origin (pUC variant)'].start,found['pMB1 origin (pUC variant)'].end)==(866,1455)
    checks.append('packaged public pUC19 feature templates match reviewed source coordinates')
    rng=random.Random(27027);text=''.join(rng.choice('ACGT') for _ in range(600));motif=starter_library().templates[0]['sequence'];text=text[:100]+motif+text[100+len(motif):]
    tab=window.current_tab();tab.core.set_sequence(Sequence(name='Generated common-feature detection',seq=text,topology='circular'));tab.set_nav(NAV_CLONE)
    panel=tab.cloning_panel;panel._method_choice.setCurrentIndex(0);workflow=panel._gibson._workflow;workflow.tabs.setCurrentIndex(0);preview=workflow.previews[0];preview.views.setCurrentIndex(0)
    dialog=FeatureLibraryDialog(tab.core,parent=window,auto_detect=True);dialog.show()
    try:
        for _ in range(200):
            QTest.qWait(50)
            if dialog.results:break
        assert len(dialog.results)==1 and dialog.results[0].start==100,dialog.status.text()
        assert not tab.core.sequence.features and dialog.apply_button.isEnabled()
        checks.append('opening detection automatically searches in the packaged background worker without applying annotations')
        proposal=dialog.review_preview;assert proposal.map.sequence is not tab.core.sequence
        proposal.views.setCurrentIndex(1);QApplication.processEvents()
        assert proposal.viewer.core is None and proposal.viewer.get_selected_range()==(100,117)
        assert not tab.core.sequence.features and 'Not yet added' in dialog.proposal_label.text()
        checks.append('proposed common features have independent read-only Map/Sequence inspection before addition')
        dialog.result_filter.setText('absent');assert dialog.visible_matches()==[] and proposal.map.sequence is None and proposal.viewer.sequence is None
        assert dialog.apply_button.isEnabled() and '1 checked match hidden' in dialog.checked_scope.text()
        checks.append('filtered-out proposals retain explicit checked-addition scope while stale visible previews are cleared')
        dialog.result_filter.clear();dialog.step_match(1);assert dialog.matches.currentRow()==0 and proposal.viewer.get_selected_range()==(100,117)
        assert len(dialog.results)==1 and not tab.core.sequence.features
        checks.append('clearing result filters restores original-row proposal navigation without changing DNA or check decisions')
        dialog.apply();dialog.reject();QApplication.processEvents();assert len(preview.map.sequence.features)==1 and preview.features.rowCount()==1
        assert preview.map_widget._act_feat.isChecked() and not preview.detect_button.isHidden()
        preview.views.setCurrentIndex(1);QApplication.processEvents();assert len(preview.viewer.sequence.features)==1
        checks.append('adding detected features refreshes Gibson map, feature list and read-only sequence inspection')
        tab.core.undo();QApplication.processEvents();assert not tab.core.sequence.features and preview.features.rowCount()==0 and tab.core.seq_str==text
        checks.append('detected annotation batches are removed from Gibson previews with one Undo and unchanged DNA')
    finally:dialog.cleanup();dialog.reject();dialog.deleteLater();tab.core._set_dirty(False)
    from core.engine import CoreEngine
    from core.features import Feature
    from core.feature_library import FeatureLibrary
    from unittest.mock import patch
    from PySide6.QtCore import Qt
    c=CoreEngine();c.set_sequence(Sequence(seq=text,topology='circular',features=[Feature(name='Stored label',type='promoter',start=100,end=117)]))
    chosen=FeatureLibrary([t for t in library.templates if t['name']=='T7 promoter'])
    review=FeatureLibraryDialog(c,chosen,parent=window)
    try:
        with patch.object(review.job,'start'):review.detect()
        review.completed({'features':[f.to_dict() for f in chosen.detect(c.sequence)]})
        assert review.matches.item(0,0).checkState()==Qt.Unchecked and not review.apply_button.isEnabled()
        assert not review.check_exact_button.isEnabled()
        assert 'Stored label' in review.proposal_details.toPlainText() and len(c.sequence.features)==1
        checks.append('matching existing annotation regions start unchecked with source labels retained for review')
        from ui.annotation_inspector import AnnotationInspector
        inspected=[]
        with patch.object(AnnotationInspector,'exec',new=lambda d:inspected.append((d.details.toPlainText(),d.reference_text,d.details.isReadOnly())) or 0):
            review.details_button.click()
        assert len(inspected)==1 and inspected[0][1]==text[100:117] and inspected[0][2]
        assert 'Not yet added.' in inspected[0][0] and 'Stored label' in inspected[0][0] and len(c.sequence.features)==1
        assert review.detail_split.widget(1) is review.proposal_details and review.proposal_details.maximumHeight()>90
        checks.append('detected proposal details retain complete reference DNA and review context without applying annotations')
    finally:review.cleanup();review.reject();review.deleteLater()
    from ui.annotation_inspector import AnnotationInspector
    from core.primers import Primer
    from ui.cloning_preview import CloningPreview
    feature=Feature(name='Generated inspector feature',type='gene',start=5,end=25,notes='Generated annotation snapshot')
    original=Sequence(seq=text,topology='circular',features=[feature],primers=[Primer(name='Generated primer',sequence=text[5:17],start=5,end=17)])
    inspector=AnnotationInspector.for_feature(original,feature,window)
    assert inspector.details.isReadOnly() and inspector.reference_text==text[5:25]
    inspector.reject();inspector.deleteLater()
    checks.append('read-only feature inspector retains exact reference DNA and annotation metadata snapshots')
    inspect_preview=CloningPreview(coordinate_input=False);inspect_preview.map.set_sequence(original);inspect_preview.sync_source();inspect_preview.views.setCurrentIndex(1)
    c=inspect_preview.viewer.canvas();_,rect=next(c._feature_geometry(0,c._bases_per_line));menu=c._context_menu(rect.center().toPoint());actions={a.text():a for a in menu.actions()}
    assert actions['View Feature Details…'].isEnabled() and not actions['Edit Feature…'].isEnabled() and not actions['Delete Feature Annotation'].isEnabled()
    seen=[]
    with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.details.toPlainText()) or 0):actions['View Feature Details…'].trigger()
    assert len(seen)==1 and 'Generated inspector feature' in seen[0]
    menu.deleteLater();inspect_preview.viewer.toggle_edit_mode();assert not c.is_edit_mode() and not inspect_preview.viewer._edit_btn.isChecked()
    checks.append('cloning preview feature details work while edit/delete actions and DNA edit mode remain disabled')
    primer=inspect_preview.viewer.sequence.primers[0];c._active_primer_site=(30,42,-1);seen=[]
    with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.details.toPlainText()) or 0):inspect_preview.viewer.primer_activated.emit(primer)
    assert '31–42 (reverse)' in seen[0] and original.primers[0].start==5
    assert inspect_preview.primers.rowCount()==1 and inspect_preview.views.tabText(3)=='Primers (1)'
    inspect_preview.primer_filter.setText('generated primer');inspect_preview._primer_row(0,0)
    assert inspect_preview.map._selection==(5,17) and original.primers[0].start==5
    checks.append('cloning previews expose searchable read-only primer records with linked primary-site selection')
    inspect_preview.close();inspect_preview.deleteLater()
    checks.append('read-only primer inspection reports the displayed alternate binding site without changing its saved primary annotation')
    from core.feature_library import FeatureLibrary
    legacy=FeatureLibrary([dict(name='Generated legacy evidence',type='CDS',sequence=text[50:110],qualifiers={'gge_match_identity':'invalid','gge_match_coverage':'.1','citation':'Generated source citation'})])
    hit=legacy.detect(Sequence(seq=text,topology='linear'))[0]
    assert hit.qualifiers['gge_match_identity']=='1.000000' and hit.qualifiers['gge_match_coverage']=='1.000000' and hit.qualifiers['gge_match_method']=='exact_dna'
    assert legacy.templates[0]['qualifiers']['gge_match_identity']=='invalid'
    checks.append('exact feature detections replace stale template scores with fresh evidence without mutating the library')
    oligo=text[50:110];changed=oligo[:25]+('A' if oligo[25]!='A' else 'C')+oligo[26:]
    partial=legacy.detect(Sequence(seq='CCC'+changed+'TTT',topology='linear'),similarity=True,min_identity=.95,min_coverage=.9)[0]
    assert partial.type=='misc_feature' and partial.qualifiers['citation']=='Generated source citation'
    assert partial.qualifiers['gge_match_identity']==f'{59/60:.6f}' and partial.qualifiers['gge_match_template_length']=='60'
    checks.append('partial feature detections retain provenance and computed match evidence while remaining putative annotations')
    from ui.primer_panel import PrimerPanel
    browsing=CoreEngine();browsing.set_sequence(Sequence(seq=text,topology='circular',primers=[Primer(name='Zulu primer',sequence=text[10:30],start=10,end=30),Primer(name='Alpha primer',sequence=text[40:64],start=40,end=64)]))
    primer_panel=PrimerPanel(browsing,parent=window)
    try:
        primer_panel.refresh();browser=primer_panel.my_primers;target=browsing.sequence.primers[0];browser.select_primer(target)
        browser._sort_by(3);browser._sort_by(3);assert browser._selected() is target
        browser._filter.setText('Zulu');assert browser._count.text()=='1 of 2'
        assert not browser._checked()
        for row in range(len(browser._rows)):browser._table.item(row,0).setCheckState(Qt.Checked)
        assert browser._checked()==browsing.sequence.primers
        with patch('ui.primer_panel.full_analysis',side_effect=AssertionError('Unexpected structural calculation')):browser._on_click(browser._table.currentRow(),1)
        assert not browsing.can_undo and browsing.sequence.primers[0] is target
        checks.append('primer browsing filters and numerically sorts without changing source identity or PCR default order')
    finally:primer_panel.close();primer_panel.deleteLater()
    bulk_core=CoreEngine();bulk_core.set_sequence(Sequence(seq=oligo+'GGG'+oligo,topology='linear'))
    bulk=FeatureLibraryDialog(bulk_core,legacy,parent=window)
    try:
        with patch.object(bulk.job,'start'):bulk.detect()
        bulk.completed({'features':[f.to_dict() for f in legacy.detect(bulk_core.sequence)]})
        assert len(bulk.results)==2
        bulk.uncheck_button.click();bulk.matches.item(1,0).setCheckState(Qt.Checked)
        bulk.result_filter.setText('1–60');assert bulk.visible_matches()==[0]
        bulk.check_exact_button.click();assert bulk.matches.item(0,0).checkState()==Qt.Checked
        bulk.uncheck_button.click()
        assert bulk.matches.item(0,0).checkState()==Qt.Unchecked and bulk.matches.item(1,0).checkState()==Qt.Checked
        assert '1 checked match hidden' in bulk.checked_scope.text() and not bulk_core.sequence.features and not bulk_core.can_undo
        bulk_core.sequence.seq='N'+bulk_core.seq_str[1:];bulk.set_visible_checks(True)
        assert not bulk.results and not bulk.check_exact_button.isEnabled() and not bulk.uncheck_button.isEnabled()
        checks.append('bulk feature choices preserve hidden checks and reject changed source DNA without adding annotations')
    finally:bulk.cleanup();bulk.reject();bulk.deleteLater()
    checks.extend(run_catalogue(window))
    return checks


def run_catalogue(window):
    """Exercise the expanded library in the actual frozen worker and review UI."""
    from Bio.Data import CodonTable
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.common_features import default_library
    from core.feature_library import FeatureLibrary,template_from_feature
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.primers import reverse_complement
    from ui.feature_library_dialog import FeatureLibraryDialog
    checks=[];library=default_library()
    assert len(library.templates)==102 and len({(t['type'],t['sequence']) for t in library.templates})==102
    assert {'mCherry','NOS promoter','Hygromycin phosphotransferase','Myc epitope tag','Firefly luciferase (luc+)'}<={t['name'] for t in library.templates}
    checks.append('102 distinct independently sourced common-feature templates load from the portable bundle')
    t=next(t for t in library.templates if t['name']=='egfp');dna=t['sequence'];table=CodonTable.unambiguous_dna_by_id[1].forward_table
    changed=''.join(next((c for c,aa in table.items() if aa==table.get(dna[i:i+3]) and c!=dna[i:i+3]),dna[i:i+3]) for i in range(0,len(dna),3))
    text=reverse_complement('C'*19+changed+'A'*23);source=Sequence(seq=text[40:]+text[:40],topology='circular')
    f=next(f for f in library.detect(source,protein=True) if f.name=='egfp' and f.strand==-1)
    assert f.parts and template_from_feature(source,f)['sequence']==changed and f.qualifiers['gge_match_method']=='exact_protein'
    checks.append('synonymously recoded CDS detection preserves reverse-strand coding order across circular origins')
    core=CoreEngine();core.set_sequence(source);review=FeatureLibraryDialog(core,FeatureLibrary([t]),window);review.show();review.detect()
    try:
        for _ in range(300):
            QTest.qWait(30)
            if review.job.process is None:break
        assert len(review.results)==1,review.status.text()
        assert review.results[0].qualifiers['gge_match_method']=='exact_protein' and 'Protein 100%' in review.matches.item(0,6).text()
        assert review.matches.item(0,0).checkState()==Qt.Checked and not core.sequence.features
        review.apply();assert len(core.sequence.features)==1;core.undo();assert not core.sequence.features
        checks.append('packaged protein-detection worker exposes separate DNA/protein evidence with reviewed single-step undo')
    finally:review.cleanup();review.reject();review.deleteLater();QApplication.processEvents()
    browser=FeatureLibraryDialog(core,parent=window)
    try:
        browser.template_filter.setText('mCherry');rows=[i for i in range(browser.templates.rowCount()) if not browser.templates.isRowHidden(i)]
        assert rows and len(rows)<102;browser.check_templates(False)
        assert all(browser.templates.item(i,0).checkState()==(Qt.Unchecked if i in rows else Qt.Checked) for i in range(102))
        checks.append('catalogue filtering and visible-template check controls retain hidden template choices')
        import sys
        from pathlib import Path
        from Bio import SeqIO
        root=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))
        record=SeqIO.read(root/'third_party/common_features/L09137.2.gb','genbank')
        core.set_sequence(Sequence(seq=str(record.seq),topology='circular'));browser.template_filter.clear();browser.detect()
        for _ in range(500):
            QTest.qWait(30)
            if browser.job.process is None:break
        assert browser._alternative_rows,browser.status.text()
        assert any('disagree on strand' in note for note in browser._alternative_notes.values())
        browser.set_visible_checks(True)
        assert all(browser.matches.item(i,0).checkState()==Qt.Unchecked for i in browser._alternative_rows)
        assert not core.sequence.features
        checks.append('overlapping plasmid annotation definitions and conflicting promoter directions remain unchecked for manual review')
    finally:browser.cleanup();browser.reject();browser.deleteLater()
    return checks
