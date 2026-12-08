"""Saved evidence validation, stale-source guards and read-only UI roundtrips."""
import os,copy,csv,io,random,unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from core.primer_database import preview_library_annotation
from core.primer_review_archive import validate_review,review_status,export_review_tsv,review_text


def fixture():
    rng=random.Random(14014);dna=''.join(rng.choice('ACGT') for _ in range(240));seq=Sequence(name='Synthetic saved review',seq=dna,topology='circular')
    entries=[dict(name='Forward tail',sequence='TTTTTT'+dna[20:44]),dict(name='Reverse tail',sequence='AAAAAA'+reverse_complement(dna[100:124])),dict(name='Origin tail',sequence='CCCCCC'+dna[230:]+dna[:14])]
    result=preview_library_annotation(seq,entries,mode='hybridization');review=dict(version=1,**{k:result[k] for k in ('reference_sha256','length','circular','options','sites')})
    for site in review['sites']:site['checked']=True
    seq.primers=[Primer.from_dict(s['primer']) for s in review['sites']];seq.file_metadata['primer_library_review']=copy.deepcopy(review)
    return seq,review


class SavedReviewModel(unittest.TestCase):
    def test_valid_review_is_independent_and_matches_both_strands_and_origin(self):
        seq,value=fixture();before=copy.deepcopy(value);review=validate_review(value);self.assertTrue(review_status(review,seq)['reference_matches']);self.assertEqual(review_status(review,seq)['present'],[True]*3)
        review['sites'][0]['primer']['name']='Changed copy';self.assertEqual(value,before)
    def test_inconsistent_fields_are_rejected_without_normalization(self):
        seq,base=fixture()
        cases=[('version',True),('length',True),('length',0),('circular','yes'),('reference_sha256','bad'),('sites',[]),('options',{})]
        for key,value in cases:
            with self.subTest(key=key,value=value):
                bad=copy.deepcopy(base);bad[key]=value
                with self.assertRaises(ValueError):validate_review(bad)
        changes=[('primer','start',True),('primer','end',999),('primer','strand',0),('primer','tm',None),('primer','sequence','ACGTNACGT'),('primer','description',[]),('primer','color',{}),('site','tm',float('nan')),('site','annealed_length',1),('site','mismatch_positions',[1]),('site','observed','A'),('site','checked','yes'),('site','prefix','A')]
        for section,key,value in changes:
            with self.subTest(section=section,key=key):
                bad=copy.deepcopy(base);target=bad['sites'][0]['primer'] if section=='primer' else bad['sites'][0];target[key]=value
                with self.assertRaises(ValueError):validate_review(bad)
    def test_reference_changes_are_separate_from_annotation_presence(self):
        seq,value=fixture();seq.primers.pop();state=review_status(value,seq);self.assertTrue(state['reference_matches']);self.assertEqual(state['present'],[True,True,False])
        seq.seq='A'+seq.seq[1:] if seq.seq[0]!='A' else 'C'+seq.seq[1:];self.assertFalse(review_status(value,seq)['reference_matches'])
        original,_=fixture();original.topology='linear';self.assertFalse(review_status(value,original)['reference_matches'])
        state=review_status(value,None);self.assertFalse(state['source_available']);self.assertIn('unavailable',review_text(value,state,0))
    def test_matching_hash_does_not_trust_forged_reference_letters(self):
        seq,value=fixture();site=value['sites'][0];changed=('A' if site['annealed'][0]!='A' else 'C')+site['annealed'][1:]
        site['annealed']=site['observed']=changed;site['primer']['sequence']=site['prefix']+changed
        validated=validate_review(value);state=review_status(validated,seq);self.assertFalse(state['reference_matches']);self.assertIn('disagree',state['reason'])
    def test_tsv_protects_formulas_and_distinguishes_unknown_from_absent(self):
        seq,value=fixture();value['sites'][0]['primer']['name']=' =HYPERLINK("example")';value['sites'][0]['tm']=None
        review=validate_review(value);rows=list(csv.DictReader(io.StringIO(export_review_tsv(review,review_status(review,None))),delimiter='\t'))
        self.assertTrue(rows[0]['name'].startswith("'"));self.assertEqual(rows[0]['saved_tm_celsius'],'');self.assertEqual(rows[0]['annotation_key_present_now'],'');self.assertEqual(rows[0]['source_available_now'],'False');self.assertEqual(rows[0]['reference_matches_now'],'')
    def test_limits_and_duplicate_sites_reject(self):
        _,base=fixture()
        for value in (dict(base,sites=base['sites']*334),dict(base,extra='x'*8_000_000),dict(base,sites=[base['sites'][0]]*2)):
            with self.assertRaises(ValueError):validate_review(value)
    def test_reporting_is_read_only_and_native_snapshot_survives(self):
        from core.file_io.project import write_project,read_project
        seq,value=fixture();before=copy.deepcopy(seq.to_dict());review=validate_review(value);state=review_status(review,seq);review_text(review,state,0);export_review_tsv(review,state)
        with TemporaryDirectory() as folder:
            path=Path(folder)/'saved.gge';write_project(seq,path,[]);restored=read_project(path)[0];self.assertEqual(validate_review(restored.file_metadata['primer_library_review']),value)
        self.assertEqual(seq.to_dict(),before)


class SavedReviewUI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def viewer(self):
        from core.engine import CoreEngine
        from ui.saved_primer_review import SavedPrimerReview
        core=CoreEngine();seq,_=fixture();core.set_sequence(seq);w=SavedPrimerReview(core);self.addCleanup(w.reject);return core,w
    def test_origin_navigation_and_annotation_presence(self):
        core,w=self.viewer();positions=[];w.position_requested.connect(positions.append);w.table.selectRow(2);w.navigate();self.assertEqual((positions[0].start,positions[0].end),(230,254));self.assertIn('across origin',w.details.toPlainText())
        core.sequence.primers=[];w.refresh_status();self.assertTrue(w.go.isEnabled());self.assertIn('0/3',w.status.text());self.assertIn('currently present: no',w.details.toPlainText())
    def test_changed_dna_blocks_navigation_immediately_and_restoration_allows_it(self):
        core,w=self.viewer();original=core.seq_str;core.sequence.seq='N'+original[1:];positions=[];w.position_requested.connect(positions.append);w.navigate();self.assertEqual(positions,[]);self.assertFalse(w.go.isEnabled())
        core.sequence.seq=original;w.navigate();self.assertEqual(len(positions),1);self.assertTrue(w.go.isEnabled())
    def test_unavailable_tab_allows_historical_copy_but_not_navigation(self):
        core,w=self.viewer();w.target_current=lambda:False;w.refresh_status();self.assertFalse(w.go.isEnabled());self.assertIn('unavailable',w.status.text());w.copy_evidence();self.assertIn('source document is unavailable',self.app.clipboard().text())
        w.target_current=lambda:True;w.refresh_status();self.assertTrue(w.go.isEnabled())
    def test_cancelled_failed_and_successful_exports_do_not_modify_document(self):
        core,w=self.viewer();before=copy.deepcopy(core.sequence.to_dict())
        with patch('ui.saved_primer_review.QFileDialog.getSaveFileName',return_value=('','')):w.export()
        with TemporaryDirectory() as folder:
            path=Path(folder)/'review.tsv'
            with patch('ui.saved_primer_review.QFileDialog.getSaveFileName',return_value=(str(path),'')):w.export()
            rows=list(csv.DictReader(io.StringIO(path.read_text(encoding='utf-8')),delimiter='\t'));self.assertEqual(len(rows),3)
            with patch('ui.saved_primer_review.QFileDialog.getSaveFileName',return_value=(str(path),'')),patch('core.protein._atomic_text',side_effect=OSError('read only')):w.export()
            self.assertIn('Could not export',w.status.text())
        self.assertEqual(core.sequence.to_dict(),before)
    def test_malformed_archive_rejects_before_qt_child_creation(self):
        from core.engine import CoreEngine
        from ui.saved_primer_review import SavedPrimerReview
        core=CoreEngine();seq,_=fixture();seq.file_metadata['primer_library_review']['sites'][0]['primer']['tm']=None;core.set_sequence(seq)
        with self.assertRaises(ValueError):SavedPrimerReview(core)
    def test_idle_refresh_caches_unchanged_source_and_timer_stops_on_close(self):
        from core.primer_review_archive import review_status as actual
        core,w=self.viewer()
        with patch('ui.saved_primer_review.review_status',wraps=actual) as check:
            for _ in range(5):w.refresh_status()
            self.assertEqual(check.call_count,0);core.sequence.primers=[];w.refresh_status();self.assertEqual(check.call_count,1)
        w.reject();self.assertFalse(w.timer.isActive())
    def test_library_entry_point_and_deleted_source_guard(self):
        from ui.main_window import MainWindow
        from ui.primer_database_dialog import PrimerDatabaseDialog
        from PySide6.QtCore import QCoreApplication,QEvent
        window=MainWindow();seq,_=fixture();window.core.set_sequence(seq);window.core._set_dirty(False);tab=window.current_tab()
        try:
            with TemporaryDirectory() as folder:
                library=PrimerDatabaseDialog(window,Path(folder)/'library.sqlite')
                try:
                    library.view_saved_review();w=library._saved_review;self.assertIsNotNone(w)
                    other=window.new_tab();second,_=fixture();other.core.set_sequence(second);other.core._set_dirty(False);window._tabs.setCurrentWidget(other)
                    library.view_saved_review();replacement=library._saved_review;self.assertIsNot(replacement,w);self.assertIs(replacement.core,other.core)
                    other.core.sequence.file_metadata['primer_library_review']['sites'][0]['primer']['name']='Updated snapshot'
                    library.view_saved_review();w=library._saved_review;self.assertIsNot(w,replacement);self.assertEqual(w.review['sites'][0]['primer']['name'],'Updated snapshot')
                    window._close_tab(window._tabs.indexOf(other));QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete);w.navigate();self.assertFalse(w.go.isEnabled());self.assertIn('unavailable',w.status.text())
                finally:library.reject()
        finally:window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


if __name__=='__main__':unittest.main()
