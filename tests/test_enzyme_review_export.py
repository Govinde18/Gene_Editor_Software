"""Cut exports preserve snapshot identity, scope and coordinates without edits."""
import csv,os,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.enzyme_review_export import export_cut_review,source_identity,validate_identity
from core.sequence import Sequence

class CutExportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.path=Path(self.temp.name)/'review.tsv'
        self.seq=Sequence(name='Generated export demo',seq='ACGT'*25,topology='linear')
        self.identity=source_identity(self.seq)
    def dialog(self,current=None):
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        d=SequenceEnzymeReview([(2,'EcoRI (3)'),(75,'BamHI (76)'),(100,'Terminal (after 100)')],100,0,100,whole_document=True,source_info=self.identity,can_navigate=current)
        self.addCleanup(d.deleteLater);self.addCleanup(d.close);return d
    def read(self):
        with self.path.open(encoding='utf-8',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
    def save(self,d):
        with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',return_value=(str(self.path),'TSV')):d.export_review()
    def test_all_matching_selected_keep_source_indices_and_identity(self):
        d=self.dialog();d.filter.setText('76')
        for index,expected in [(0,['2','75','100']),(1,['75']),(2,['75'])]:
            d.export_scope.setCurrentIndex(index);self.save(d);rows=self.read()
            self.assertEqual([r['cut_boundary_0based'] for r in rows],expected)
            self.assertTrue(all(r['reference_sha256']==self.identity['sha256'] and r['source_name']==self.seq.name and r['captured_utc']==d.captured_utc for r in rows))
            self.assertEqual(rows[0]['filter_text'],'76')
    def test_endpoint_and_quoted_formula_cells(self):
        identity=dict(self.identity,name='=unsafe\tname\nline')
        export_cut_review(self.path,[(100,'@terminal\tname (after 100)')],identity,0,100,'entire_dna','all','+formula',True,'captured')
        r=self.read()[0];self.assertEqual(r['cut_before_base_1based'],'');self.assertEqual(r['boundary_label'],'after base 100')
        self.assertEqual(r['source_name'],"'=unsafe\tname\nline");self.assertEqual(r['enzyme_names'],"'@terminal\tname");self.assertEqual(r['filter_text'],"'+formula")
    def test_changed_source_exports_old_identity_and_blocks_navigation(self):
        state=[True];d=self.dialog(lambda:state[0]);old=d.source_info.copy();self.seq.seq='T'*100;state[0]=False
        self.save(d);r=self.read()[0];self.assertEqual(r['source_matches_now'],'False');self.assertEqual(r['reference_sha256'],old['sha256']);self.assertFalse(d.go.isEnabled())
        self.assertEqual(self.seq.seq,'T'*100);self.assertIn(old['sha256'],d.evidence())
    def test_cancel_and_empty_filter_scope_do_not_write(self):
        d=self.dialog()
        with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',return_value=('','')):d.export_review()
        self.assertFalse(self.path.exists());d.filter.setText('absent');d.export_scope.setCurrentIndex(1)
        self.assertFalse(d.export_button.isEnabled())
        with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName') as picker:d.export_review();picker.assert_not_called()
    def test_atomic_failure_preserves_existing_file_and_error(self):
        d=self.dialog();self.path.write_text('original')
        with patch('core.enzyme_review_export.os.replace',side_effect=OSError('Blocked write')):self.save(d)
        self.assertEqual(self.path.read_text(),'original');self.assertEqual(list(Path(self.temp.name).glob('.enzyme-review-*')),[])
        d.refresh_status();self.assertIn('Blocked write',d.export_status.text())
    def test_invalid_metadata_and_scope_rejected_before_writing(self):
        for identity,start,end,scope in [(dict(self.identity,sha256=''),0,100,'entire_dna'),(self.identity,1,100,'entire_dna'),(self.identity,0,50,'current_line')]:
            with self.assertRaises(ValueError):export_cut_review(self.path,[(75,'Cut')],identity,start,end,scope,'all','',True,'captured')
        self.assertFalse(self.path.exists())
    def test_unknown_identity_is_explicit(self):
        identity=validate_identity(None,100)
        export_cut_review(self.path,[(2,'Cut')],identity,0,100,'entire_dna','all','',False,'captured')
        r=self.read()[0];self.assertEqual(r['reference_sha256'],'');self.assertEqual(r['topology'],'unknown')
    def test_current_line_export_has_explicit_review_range(self):
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        d=SequenceEnzymeReview([(75,'BamHI (76)')],100,60,100,source_info=self.identity)
        self.addCleanup(d.deleteLater);self.addCleanup(d.close);self.save(d)
        r=self.read()[0];self.assertEqual((r['review_scope'],r['review_start_1based'],r['review_end_1based']),('current_line','61','100'))
    def test_identity_is_captured_independently_of_caller_dictionary(self):
        d=self.dialog();original=d.source_info.copy();self.identity['name']='Changed outside';self.identity['sha256']='f'*64
        self.save(d);r=self.read()[0];self.assertEqual(r['source_name'],original['name']);self.assertEqual(r['reference_sha256'],original['sha256'])
    def test_recheck_source_after_save_dialog(self):
        state=[True];d=self.dialog(lambda:state[0])
        def picker(*args):state[0]=False;return str(self.path),'TSV'
        with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',side_effect=picker):d.export_review()
        self.assertEqual(self.read()[0]['source_matches_now'],'False')

if __name__=='__main__':unittest.main()
