"""Asynchronous product comparison, sequence evidence and export guards."""
import os,time,random,copy,unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from core.pcr_plan import preview_pcr,restore_pcr_products,plan_pcr
from core.pcr_evidence import product_evidence,selected_evidence_text


def fixture(repeated=True,ambiguous=False):
    rng=random.Random(15015);dna=''.join(rng.choice('ACGT') for _ in range(240))
    if repeated:dna=dna[:80]+dna[20:40]+dna[100:]
    if ambiguous:dna=dna[:115]+'N'+dna[116:]
    return Sequence(name='Synthetic product comparison',seq=dna,topology='linear')


def primers(s):return Primer(name='F',sequence='AAAAAA'+s.seq[20:40]),Primer(name='R',sequence=reverse_complement(s.seq[160:180]))


class PCRProductModel(unittest.TestCase):
    def test_worker_payload_is_compact_and_restores_exact_product_choices(self):
        s=fixture();f,r=primers(s);preview=preview_pcr(s.to_dict(),f.to_dict(),r.to_dict());products,counts=restore_pcr_products(preview,s)
        self.assertEqual(counts,(2,1));self.assertEqual([p.f_start for p in products],[80,20]);self.assertEqual(products[0].amplicon,'AAAAAA'+s.seq[80:180]);self.assertNotIn('amplicon',preview['products'][0]);self.assertEqual(s.primers,[])
    def test_changed_reference_and_corrupt_product_evidence_are_rejected(self):
        s=fixture();f,r=primers(s);preview=preview_pcr(s.to_dict(),f.to_dict(),r.to_dict());changed=s.clone();changed.seq='N'+s.seq[1:]
        with self.assertRaises(ValueError):restore_pcr_products(preview,changed)
        for key,value in [('size',1),('product_sha256','wrong')]:
            bad=copy.deepcopy(preview);bad['products'][0][key]=value
            with self.assertRaises(ValueError):restore_pcr_products(bad,s)
        bad=copy.deepcopy(preview);bad['products'][0]['forward']['start']+=1;bad['products'][0]['forward']['end']+=1
        with self.assertRaises(ValueError):restore_pcr_products(bad,s)
    def test_sequence_budget_fails_before_returning_partial_candidates(self):
        s=fixture();f,r=primers(s)
        with patch('core.pcr_plan.MAX_TOTAL_PRODUCT_BASES',100):
            with self.assertRaisesRegex(ValueError,'total bases'):plan_pcr(s,f,r)
        with self.assertRaises(ValueError):preview_pcr(s.to_dict(),dict(name='bad',sequence='ACGTNACGTACGT'),r.to_dict())
    def test_binding_evidence_retains_full_oligos_suffixes_and_both_hashes(self):
        from core.workspace_state import reference_hash
        from core.file_io.project import write_project,read_project
        s=fixture();f,r=primers(s);product=plan_pcr(s,f,r)[0][0];data=product_evidence(product,12,2)
        self.assertEqual(data['binding_evidence'][0]['prefix'],'AAAAAA');self.assertEqual(data['binding_evidence'][1]['reference'],r.sequence)
        self.assertEqual(data['product_sha256'],reference_hash(product.amplicon));self.assertEqual(data['template_sha256'],reference_hash(s.seq));self.assertNotIn('template_seq',data)
        saved=Sequence(seq=product.amplicon,file_metadata={'pcr_review':data})
        with TemporaryDirectory() as folder:
            path=Path(folder)/'product.gge';write_project(saved,path,[]);self.assertEqual(read_project(path)[0].file_metadata['pcr_review'],data)
    def test_ambiguous_interior_keeps_sequence_but_has_no_gc_or_melt_estimate(self):
        s=fixture(ambiguous=True);f,r=primers(s);product=plan_pcr(s,f,r)[0][0]
        self.assertEqual(product.ambiguous_bases,1);self.assertIsNone(product.gc);self.assertIsNone(product.tm);self.assertIn('GC and Tm are unavailable',selected_evidence_text(product,12,2))
        lower=fixture();lower.seq=lower.seq.lower();f,r=primers(lower);known=plan_pcr(lower,f,r)[0][0];self.assertEqual(known.ambiguous_bases,0);self.assertIsNotNone(known.gc);self.assertEqual(known.amplicon,known.amplicon.upper())


class PCRProductUI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def window(self,ambiguous=False,start=True):
        from core.engine import CoreEngine
        from ui.pcr_window import PCRWindow
        core=CoreEngine();s=fixture(ambiguous=ambiguous);core.set_sequence(s);w=PCRWindow(core);self.addCleanup(w.reject);f,r=primers(s);w._fwd_seq.setText(f.sequence);w._rev_seq.setText(r.sequence)
        if start:w._run();self.wait(w)
        return core,w
    def wait(self,w):
        from PySide6.QtTest import QTest
        started=time.monotonic();ticks=0
        while w._job.process is not None and time.monotonic()-started<20:QTest.qWait(30);ticks+=1
        self.assertIsNone(w._job.process,w._status.text());return ticks
    def test_background_search_is_cancellable_and_ui_events_keep_running(self):
        core,w=self.window(start=False);w._run();self.assertIsNotNone(w._job.process);self.assertTrue(w._cancel.isEnabled());self.assertFalse(w._run_button.isEnabled());self.assertGreater(self.wait(w),0)
        self.assertEqual(w._product_table.rowCount(),2);self.assertIsNone(w.result);self.assertTrue(w._run_button.isEnabled())
        w._run();w._cancel_search();self.assertIsNone(w._job.process);self.assertEqual(w._product_table.rowCount(),0);self.assertIn('cancelled',w._status.text())
    def test_table_and_combo_select_same_product_and_clear_placeholder_state(self):
        core,w=self.window();self.assertIsNone(w.result);w._product_table.selectRow(1);self.assertEqual(w._products.currentIndex(),2);self.assertEqual(w.result.f_start,20)
        w._products.setCurrentIndex(1);self.assertEqual(w._product_table.currentRow(),0);self.assertEqual(w.result.f_start,80)
        self.assertIn('Annealed oligo',w._evidence.toPlainText());w._products.setCurrentIndex(0);self.assertIsNone(w.result);self.assertFalse(any(b.isEnabled() for b in w._product_actions));self.assertIn('Choose',w._status.text())
    def test_changed_inputs_cancel_pending_search_and_source_guard_discards_results(self):
        core,w=self.window(start=False);f,r=primers(core.sequence);preview=preview_pcr(core.sequence.to_dict(),f.to_dict(),r.to_dict());w._run();w._min_match.setValue(18);self.assertIsNone(w._job.process);self.assertIsNone(w._source_fingerprint)
        w._completed(preview);self.assertEqual(w._plans,[]);self.assertIn('Template changed',w._status.text())
        w._run();core.sequence.seq='N'+core.seq_str[1:];self.wait(w);self.assertEqual(w._product_table.rowCount(),0);self.assertIsNone(w.result)
    def test_copy_evidence_and_native_product_are_current_and_reference_specific(self):
        core,w=self.window();w._products.setCurrentIndex(1);w._copy_evidence();self.assertIn('Product SHA-256',self.app.clipboard().text());product=w._amplicon_sequence();data=product.file_metadata['pcr_review'];self.assertEqual(data['product_length'],len(product));self.assertEqual(data['compatible_products'],2);self.assertEqual(data['binding_evidence'][0]['start'],80)
        self.assertIn('Oriented reference',product.comments)
        core.sequence.seq='N'+core.seq_str[1:];self.app.clipboard().setText('preserve');w._copy_evidence();self.assertEqual(self.app.clipboard().text(),'preserve')
    def test_ambiguous_product_disables_melt_instead_of_inventing_estimate(self):
        core,w=self.window(ambiguous=True);w._products.setCurrentIndex(1);self.assertEqual(w._curves.melt(),[]);self.assertIn('GC unavailable',w._status.text());self.assertIn('ambiguous product bases',w._valid.toPlainText());w._curves.show();self.app.processEvents();self.assertFalse(w._curves.grab().isNull())
    def test_fasta_export_cancellation_and_write_failure_preserve_document(self):
        core,w=self.window();w._products.setCurrentIndex(1);before=copy.deepcopy(core.sequence.to_dict())
        with patch('ui.pcr_window.QFileDialog.getSaveFileName',return_value=('','')):w._export_fasta()
        with TemporaryDirectory() as folder:
            path=Path(folder)/'product.fasta'
            with patch('ui.pcr_window.QFileDialog.getSaveFileName',return_value=(str(path),'')):w._export_fasta()
            self.assertEqual(''.join(path.read_text().splitlines()[1:]),w.result.amplicon);old=path.read_bytes()
            with patch('ui.pcr_window.QFileDialog.getSaveFileName',return_value=(str(path),'')),patch('core.protein._atomic_text',side_effect=OSError('read only')),patch('ui.pcr_window.QMessageBox.warning') as warning:w._export_fasta();self.assertTrue(warning.called)
            self.assertEqual(path.read_bytes(),old)
        self.assertEqual(core.sequence.to_dict(),before)
    def test_close_cancels_worker_and_disconnects_core_listeners(self):
        core,w=self.window(start=False);w._run();w.reject();self.assertIsNone(w._job.process)
        self.assertTrue(all(w._invalidate not in core._listeners[event] for event in w._source_events))


if __name__=='__main__':unittest.main()
