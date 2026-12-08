"""Packaged sequence enzyme lanes and overflow review on generated data."""
def run(window):
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from restriction.digest import CutSite
    from ui.sequence_viewer import SequenceViewer
    from ui.sequence_enzyme_review import SequenceEnzymeReview
    from PySide6.QtTest import QTest
    def clipboard_ready(expected):
        # Native Windows clipboard ownership can settle after the current event.
        # Keep exact-content assertions and fail if the original copy never lands.
        for _ in range(100):
            if QApplication.clipboard().text()==expected:return
            QTest.qWait(20)
        assert QApplication.clipboard().text()==expected,repr(QApplication.clipboard().text())
    viewer=SequenceViewer();viewer.resize(950,750);viewer.set_sequence(Sequence(name='Generated enzyme lanes',seq='ACGT'*60,topology='circular'));viewer.show();c=viewer.canvas();c.set_line_width(60)
    c.set_enzyme_sites([CutSite('Synthetic enzyme '+str(i),i,i,i+4,1) for i in range(55)]);QApplication.processEvents();assert not viewer.grab().isNull()
    rects=[g[3] for g in c._enzyme_geometry(0) if g[0]=='enzyme']
    assert c._enzyme_label_overflow[0] and max(row for labels in c._enzyme_label_layout.values() for _,_,row in labels)<=5
    assert not any(a.intersects(b) for i,a in enumerate(rects) for b in rects[i+1:])
    rows=sorted(c._enzyme_label_details.items());dialog=SequenceEnzymeReview(rows,len(c.sequence),0,60,viewer)
    dialog.cut_requested.connect(c.set_caret);dialog.table.selectRow(25);dialog.copy_list();clipboard_ready(dialog.evidence());assert 'Synthetic enzyme 54' in QApplication.clipboard().text();dialog.navigate();assert c.caret()==25;dialog.deleteLater()
    checks=['bounded sequence enzyme labels retain complete names in a read-only overflow review with cut navigation']
    review=SequenceEnzymeReview([(1,'EcoRI (2)'),(10,'BamHI, EcoRI (11)'),(20,'BamHI (21)')],60,0,60,viewer)
    review.show();review.activateWindow();QApplication.processEvents()
    review.keep_open.setChecked(True);review.filter.setText('EcoRI');review.step(1);review.cut_requested.connect(c.set_caret);review.navigate()
    assert c.caret()==10 and review.visible_rows()==[0,1]
    review.copy_selection();clipboard_ready(review.evidence(selected_only=True));assert 'BamHI, EcoRI (11)' in QApplication.clipboard().text() and 'BamHI (21)' not in QApplication.clipboard().text()
    review.copy_list();clipboard_ready(review.evidence());copied=QApplication.clipboard().text();assert 'BamHI (21)' in copied,repr(copied)
    checks.append('sequence enzyme reviews filter cut groups and preserve selected-versus-all copy scope during repeated navigation')
    review.filter.setText('absent');assert not review.go.isEnabled() and not review.copy_selected.isEnabled();review.filter.clear();assert review.go.isEnabled()
    review.can_navigate=lambda:False;review.navigate();assert not review.go.isEnabled();review.reject();review.deleteLater()
    checks.append('empty enzyme-review results and changed sources disable selected-cut navigation')
    whole=SequenceEnzymeReview([(i,f'Generated{i} ({i+1:,})') for i in range(20000)],20000,0,20000,viewer,whole_document=True)
    whole.filter.setText('Generated19999');assert whole.model.rowCount()==1 and whole.selected_row()==19999
    selected=[];whole.cut_requested.connect(selected.append);whole.keep_open.setChecked(True);whole.navigate();assert selected==[19999]
    whole.copy_selection();clipboard_ready(whole.evidence(selected_only=True));assert 'Generated19999 (20,000)' in QApplication.clipboard().text();whole.reject();whole.deleteLater()
    checks.append('whole-DNA enzyme review uses lazy rows and retains far-cut coordinates after filtering')
    viewer._search_mode.setCurrentText('Enzymes');viewer._find.setText('Refresh')
    viewer.set_enzyme_sites([CutSite('Refresh',10,10,14,1,'ACGT')]);assert len(viewer._search_results)==1
    viewer.set_enzyme_sites([]);assert viewer._search_results==[]
    checks.append('enzyme-name search results refresh immediately when the selected sites change')
    c.set_enzyme_sites([CutSite('Cross-line',55,58,62,1)]);assert c._enzyme_marks_by_line[0][0][:2]==(58,1) and c._enzyme_marks_by_line[1][0][:2]==(62,-1)
    c.set_sequence(Sequence(seq='ACGT'*15,topology='linear'));c.set_enzyme_sites([CutSite('Terminal',55,60,60,1)]);assert 'after 60' in next(c._enzyme_geometry(0))[2]
    viewer.close();viewer.deleteLater();checks.append('sequence display retains staggered strand cuts across rows and cuts at a linear endpoint')
    from core.enzyme_review_export import source_identity
    from unittest.mock import patch
    import tempfile,csv
    from pathlib import Path
    source=Sequence(name='Generated export snapshot',seq='ACGT'*25,topology='linear')
    exported=SequenceEnzymeReview([(2,'Early (3)'),(75,'Late (76)'),(100,'Terminal (after 100)')],100,0,100,whole_document=True,source_info=source_identity(source))
    exported.filter.setText('Late');exported.export_scope.setCurrentIndex(1)
    with tempfile.TemporaryDirectory() as folder:
        target=Path(folder)/'cuts.tsv'
        with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',return_value=(str(target),'')):exported.export_review()
        with target.open(encoding='utf-8',newline='') as stream:records=list(csv.DictReader(stream,delimiter='\t'))
        assert len(records)==1 and records[0]['cut_boundary_0based']=='75' and records[0]['reference_sha256']==source_identity(source)['sha256']
        checks.append('packaged cut export preserves matching scope, source fingerprint and original boundary')
        exported.can_navigate=lambda:False;exported.export_scope.setCurrentIndex(0)
        with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',return_value=(str(target),'')):exported.export_review()
        with target.open(encoding='utf-8',newline='') as stream:records=list(csv.DictReader(stream,delimiter='\t'))
        assert len(records)==3 and records[-1]['cut_before_base_1based']=='' and records[-1]['source_matches_now']=='False'
        checks.append('packaged historical exports retain the linear terminal boundary and changed-source status')
    exported.reject();exported.deleteLater()
    from core.primers import Primer,reverse_complement
    from core.hybridization import display_primers
    p=Primer(name='Generated repeated primer',sequence='ACGTTGCAAGTC',start=2,end=14)
    sequence=Sequence(name='Generated hybridization selection',seq='GG'+p.sequence+'N'*14+p.sequence+'N'*14+reverse_complement(p.sequence)+'CC',topology='linear',primers=[p],hybridization=dict(enabled=True,min_match=12,min_tm=0))
    linked=SequenceViewer();linked.set_sequence(sequence)
    activated=[];linked.primer_activated.connect(activated.append)
    sites=linked.canvas()._display_primers
    assert [(s.start,s.strand) for s in sites]==[(2,1),(28,1),(54,-1)]
    for site in sites[1:]:
        assert linked.canvas()._select_primer(site,scroll=False) is p
        assert linked.get_selected_range()==(site.start,site.end) and linked.canvas()._active_primer is p
    checks.append('displayed alternate and reverse hybridization sites select clicked coordinates while retaining source primer identity')
    assert [site.start for site in sites if linked.canvas()._primer_is_active(site)]==[54]
    checks.append('only the clicked hybridization site receives the active-primer selection outline')
    crossing=Primer(name='Generated origin primer',sequence='ACGTACGTACGT',start=74,end=86)
    circle=Sequence(seq='ACGT'*20,topology='circular',primers=[crossing])
    linked.set_sequence(circle)
    for part in display_primers(circle,split=True):
        assert linked.canvas()._select_primer(part,scroll=False) is crossing and linked.get_selected_ranges()==[(0,6),(74,80)]
    linked.close();linked.deleteLater()
    checks.append('split circular primer tracks retain their complete binding interval and original annotation identity')
    dense=SequenceViewer();dense.resize(1000,800)
    labels=[Primer(name='Generated long primer '+str(i)+' alias '*30,sequence='ACGTACGT',start=2+i*5,end=10+i*5,strand=1 if i<4 else -1) for i in range(8)]
    dense.set_sequence(Sequence(seq='ACGT'*30,topology='linear',primers=labels));dense.canvas().set_line_width(60)
    c=dense.canvas();geometry=list(c._primer_geometry(0));assert len(geometry)==8
    for i,(primer,arrow,label,text) in enumerate(geometry):
        assert label.left()>=c._left and label.right()<=c._x_for_index(59)+c._cw and '…' in text
        assert not any(label.intersects(other[2]) for other in geometry[i+1:])
    dense.show();QApplication.processEvents();assert not dense.grab().isNull();dense.close();dense.deleteLater()
    checks.append('crowded primer labels use font-spaced disjoint rows and bounded elision without losing their arrows')
    return checks
