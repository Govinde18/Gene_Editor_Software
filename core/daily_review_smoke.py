"""Portable daily review checks with generated DNA and independent sources."""
def run(window):
    from unittest.mock import patch
    from PySide6.QtWidgets import QWidget,QTabWidget,QApplication
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest
    from core.feature_library import FeatureLibrary
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from ui.feature_library_dialog import FeatureLibraryDialog
    from ui.document_overview import DocumentOverview
    dna='ACGTTGCAAGTCCTGATCGA';library=FeatureLibrary([dict(name='Generated reviewed site',type='promoter',sequence=dna),dict(name='Generated Kozak',type='regulatory',sequence='GCCACCATGG',allow_short=True)])
    checks=[];core=CoreEngine();core.set_sequence(Sequence(seq='CCC'+dna+'CCC',topology='linear'))
    review=FeatureLibraryDialog(core,library,window);review.show();review.detect()
    try:
        for _ in range(300):
            QTest.qWait(30)
            if review.job.process is None:break
        assert len(review.results)==1,review.status.text();review.review_preview.views.setCurrentIndex(1);QApplication.processEvents();selection=review.review_preview.viewer.get_selected_range()
        assert review.search_options.isHidden() and review.proposal_details.isHidden() and review.matches.isColumnHidden(5)
        review.options_button.setChecked(True);review.full_descriptions.setChecked(True);QApplication.processEvents()
        assert not review.search_options.isHidden() and not review.proposal_details.isHidden() and not review.matches.isColumnHidden(5)
        review.options_button.setChecked(False);review.full_descriptions.setChecked(False)
        assert review.review_preview.viewer.get_selected_range()==selection and review.matches.item(0,0).checkState()==Qt.Checked and not core.sequence.features
        checks.append('compact/full annotation review keeps DNA selection and checked proposals while exposing search options on demand')
    finally:review.cleanup();review.reject();review.deleteLater()
    host=QWidget(window);host._tabs=QTabWidget(host);tabs=[]
    for name,text in [('Alpha','CCC'+dna+'CCC'),('Beta','GCCACCATGG'+'CCC'+dna+'CCC')]:
        tab=QWidget();tab.core=CoreEngine();tab.core.set_sequence(Sequence(name=name,seq=text,topology='linear'));host._tabs.addTab(tab,name);tabs.append(tab)
    bulk=DocumentOverview(host);bulk.show()
    try:
        with patch('core.feature_sources.available_library',return_value=(library,None)):bulk.detect()
        for _ in range(400):
            QTest.qWait(30)
            if bulk.job.process is None:break
        assert bulk.results and len(bulk.rows)==3,bulk.status.text()
        assert not bulk.apply_button.isEnabled();bulk.check_visible(True)
        short=next(i for i,(doc,f) in enumerate(bulk.rows) if f['name']=='Generated Kozak');assert bulk.matches.item(short,0).checkState()==Qt.Unchecked
        assert bulk.table.item(0,6).text()=='Unsaved'
        checks.append('multi-document background review uses available library templates and leaves short motifs for individual review')
        bulk.result_filter.setText('Alpha');bulk.check_visible(False);assert '1 hidden' in bulk.checked_scope.text()
        bulk.apply();assert not tabs[0].core.sequence.features and len(tabs[1].core.sequence.features)==1
        tabs[1].core.undo();assert not tabs[1].core.sequence.features
        checks.append('filtered multi-document choices include explicit hidden scope and preserve separate per-document undo')
        with patch('core.feature_sources.available_library',return_value=(library,None)),patch.object(bulk.job,'start'):bulk.detect()
        from core.bulk_annotation import detect_documents
        result=detect_documents([tab.core.sequence.to_dict() for tab in bulk.selected],library.templates,protein=True)
        tabs[0].core.sequence.name='Changed source';bulk.completed(result);assert bulk.results is None and not bulk.apply_button.isEnabled()
        assert 'changed' in bulk.status.text();bulk.close_button.click();assert bulk.job.process is None
        checks.append('late results from changed documents are rejected and closing multi-document review cancels background work')
    finally:bulk.reject();bulk.deleteLater();host.deleteLater()
    return checks
