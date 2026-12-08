"""Daily review keeps selections, source evidence and per-document Undo intact."""
import os,unittest,copy
os.environ.setdefault('QT_QPA_PLATFORM','offscreen');os.environ.setdefault('GOVINDE_LOCAL_FEATURES','0')
from unittest.mock import patch
from PySide6.QtWidgets import QApplication,QWidget,QTabWidget
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.feature_library import FeatureLibrary
from core.compatibility import content_fingerprint
from core.bulk_annotation import detect_documents

DNA='ACGTTGCAAGTCCTGATCGA'

class Window(QWidget):
    def __init__(self):super().__init__();self._tabs=QTabWidget(self)
    def add(self,name,text):
        tab=QWidget();tab.core=CoreEngine();tab.core.set_sequence(Sequence(name=name,seq=text,topology='linear'));self._tabs.addTab(tab,name);return tab

class DailyReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def library(self):return FeatureLibrary([dict(name='Reviewed site',type='promoter',sequence=DNA,qualifiers={'citation':'Generated source reference'})])
    def overview(self):
        from ui.document_overview import DocumentOverview
        w=Window();a=w.add('Alpha','CCC'+DNA+'CCC');b=w.add('Beta','AAA'+DNA+'AAA');d=DocumentOverview(w)
        self.addCleanup(w.deleteLater);self.addCleanup(d.deleteLater);self.addCleanup(d.reject)
        with patch('core.feature_sources.available_library',return_value=(self.library(),None)),patch.object(d.job,'start'):d.detect()
        result=detect_documents([t.core.sequence.to_dict() for t in d.selected],self.library().templates);d.completed(result)
        return d,w,a,b

    def test_compact_and_full_views_preserve_proposal_checks_selection_and_dna(self):
        from ui.feature_library_dialog import FeatureLibraryDialog
        c=CoreEngine();c.set_sequence(Sequence(seq='CCC'+DNA+'CCC',topology='linear'));before=copy.deepcopy(c.sequence.to_dict());d=FeatureLibraryDialog(c,self.library())
        try:
            with patch.object(d.job,'start'):d.detect()
            d.completed({'features':[f.to_dict() for f in d.library.detect(c.sequence)]})
            d.review_preview.views.setCurrentIndex(1);self.app.processEvents()
            selected=d.review_preview.viewer.get_selected_range();checks=[d.matches.item(i,0).checkState() for i in range(d.matches.rowCount())]
            self.assertTrue(d.search_options.isHidden());self.assertTrue(d.proposal_details.isHidden());self.assertTrue(d.matches.isColumnHidden(5))
            d.options_button.setChecked(True);d.full_descriptions.setChecked(True)
            self.assertFalse(d.search_options.isHidden());self.assertFalse(d.proposal_details.isHidden());self.assertFalse(d.matches.isColumnHidden(5));self.assertIn('Generated source reference',d.proposal_details.toPlainText())
            d.options_button.setChecked(False);d.full_descriptions.setChecked(False)
            self.assertEqual(d.review_preview.viewer.get_selected_range(),selected);self.assertEqual(checks,[d.matches.item(i,0).checkState() for i in range(d.matches.rowCount())]);self.assertEqual(c.sequence.to_dict(),before);self.assertFalse(c.can_undo)
        finally:d.reject();d.deleteLater()

    def test_bulk_results_begin_unchecked_and_filter_retains_hidden_apply_scope(self):
        d,w,a,b=self.overview();self.assertFalse(d.apply_button.isEnabled());d.check_visible(True);self.assertTrue(d.apply_button.isEnabled())
        d.result_filter.setText('Alpha');self.assertTrue(d.matches.isRowHidden(1));self.assertIn('1 hidden',d.checked_scope.text());d.check_visible(False)
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked);self.assertEqual(d.matches.item(1,0).checkState(),Qt.Checked)
        d.apply();self.assertEqual(a.core.sequence.features,[]);self.assertEqual(len(b.core.sequence.features),1);self.assertFalse(a.core.can_undo);b.core.undo();self.assertEqual(b.core.sequence.features,[])

    def test_bulk_source_change_blocks_late_results_before_they_are_shown(self):
        d,w,a,b=self.overview();result=d.results;a.core.sequence.name='Changed source';d.completed(result)
        self.assertIsNone(d.results);self.assertEqual(d.matches.rowCount(),0);self.assertFalse(d.apply_button.isEnabled());self.assertIn('changed',d.status.text())

    def test_bulk_closed_source_blocks_details_and_application(self):
        d,w,a,b=self.overview();d.check_visible(True);w._tabs.removeTab(w._tabs.indexOf(b));d.open_details();d.apply()
        self.assertIsNone(d.results);self.assertFalse(a.core.sequence.features);self.assertFalse(b.core.sequence.features)

    def test_bulk_read_only_details_and_hidden_filter_have_no_source_side_effects(self):
        d,w,a,b=self.overview();before=[copy.deepcopy(t.core.sequence.to_dict()) for t in (a,b)]
        d.matches.setCurrentCell(0,1);self.assertIn('Generated source reference',d.details.toPlainText())
        def inspect(inspector):
            self.assertTrue(inspector.reference.isReadOnly());self.assertIn(DNA,inspector.reference_text);return 0
        with patch('ui.annotation_inspector.AnnotationInspector.exec',new=inspect):d.open_details()
        d.result_filter.setText('no such result');self.assertEqual(d.details.toPlainText(),'');self.assertFalse(d.details_button.isEnabled())
        self.assertEqual([t.core.sequence.to_dict() for t in (a,b)],before)

    def test_bulk_recommended_keeps_short_and_overlapping_alternatives_unchecked(self):
        from ui.document_overview import DocumentOverview
        w=Window();a=w.add('Context','AAA'+'GCCACCATGG'+'CCC'+DNA+'CCC');d=DocumentOverview(w)
        try:
            lib=FeatureLibrary(self.library().templates+[dict(name='Short Kozak',type='regulatory',sequence='GCCACCATGG',allow_short=True),dict(name='Nested definition',type='promoter',sequence=DNA[2:-2])])
            with patch('core.feature_sources.available_library',return_value=(lib,None)),patch.object(d.job,'start'):d.detect()
            d.completed(detect_documents([a.core.sequence.to_dict()],lib.templates));d.check_visible(True)
            chosen=[f['name'] for i,(doc,f) in enumerate(d.rows) if d.matches.item(i,0).checkState()==Qt.Checked]
            self.assertEqual(chosen,['Reviewed site']);self.assertFalse(a.core.sequence.features)
        finally:d.reject();d.deleteLater();w.deleteLater()

    def test_bulk_detection_uses_the_available_reference_and_requests_protein_recognition(self):
        d,w,a,b=self.overview();lib=self.library()
        with patch('core.feature_sources.available_library',return_value=(lib,{'source_features':1})),patch.object(d.job,'start') as start:d.detect()
        self.assertEqual(start.call_args.kwargs['templates'],lib.templates);self.assertTrue(start.call_args.kwargs['protein'])

    def test_bulk_cancel_and_close_stop_background_work_without_annotations(self):
        from ui.document_overview import DocumentOverview
        w=Window();a=w.add('Background',DNA);d=DocumentOverview(w);d.show()
        try:
            with patch('core.feature_sources.available_library',return_value=(self.library(),None)):d.detect()
            self.assertIsNotNone(d.job.process);self.assertTrue(d.cancel_button.isEnabled());d.cancel_button.click()
            self.assertIsNone(d.job.process);self.assertTrue(d.progress.isHidden());self.assertFalse(a.core.sequence.features)
            with patch('core.feature_sources.available_library',return_value=(self.library(),None)):d.detect()
            d.close_button.click();self.assertIsNone(d.job.process);self.assertFalse(a.core.sequence.features)
        finally:d.reject();d.deleteLater();w.deleteLater()

    def test_bulk_backend_protein_option_finds_a_synonymously_recoded_reporter(self):
        from test_common_feature_catalogue import reporter,recode
        t=reporter();s=Sequence(seq=recode(t['sequence']),topology='linear')
        self.assertEqual(detect_documents([s.to_dict()],[t])['documents'][0]['features'],[])
        f=detect_documents([s.to_dict()],[t],protein=True)['documents'][0]['features'][0]
        self.assertEqual(f['qualifiers']['gge_match_method'],'exact_protein')

class LibraryConstructionTests(unittest.TestCase):
    def test_reference_cache_isolated_from_open_library_edits_and_reloads_changed_bytes(self):
        import tempfile
        from pathlib import Path
        from test_local_feature_sources import reference
        from core.feature_sources import read_feature_reference,available_library
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'reference.ftrs';reference(path);lib,report=read_feature_reference(path);before=report['sha256']
            lib.templates.clear();report['skipped'].append({'name':'Not from source'})
            again,clean=read_feature_reference(path);self.assertEqual(len(again.templates),3);self.assertEqual(clean['skipped'],[])
            merged,_=available_library(path);self.assertGreater(len(merged.templates),3);self.assertEqual(len(read_feature_reference(path)[0].templates),3)
            path.write_bytes(path.read_bytes().replace(b'Generated promoter',b'Updated__ promoter'))
            changed,new_report=read_feature_reference(path);self.assertNotEqual(new_report['sha256'],before);self.assertIn('Updated__ promoter',{t['name'] for t in changed.templates})

    def test_bulk_construction_matches_sequential_validation_and_duplicate_handling(self):
        templates=[dict(name=' Template '+str(i)+' ',sequence=DNA.lower(),qualifiers={'note':['Nested value']}) for i in range(1500)]
        templates+=templates[:20];bulk=FeatureLibrary(templates);sequential=FeatureLibrary()
        for t in templates:sequential.add(t)
        self.assertEqual(bulk.templates,sequential.templates);self.assertEqual(len(bulk.templates),1500)
        templates[0]['qualifiers']['note'].append('Changed input');self.assertEqual(bulk.templates[0]['qualifiers']['note'],['Nested value'])

    def test_later_additions_still_respect_direct_public_template_edits(self):
        lib=FeatureLibrary([dict(name='Editable source',sequence=DNA)]);lib.templates[0]['sequence']='A'*20
        self.assertTrue(lib.add(dict(name='Editable source',sequence=DNA)));self.assertFalse(lib.add(dict(name='Editable source',sequence=DNA)))

if __name__=='__main__':unittest.main()
