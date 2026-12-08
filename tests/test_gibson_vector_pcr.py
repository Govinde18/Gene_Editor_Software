"""Gibson vector preparation through existing or custom literal PCR primers."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from unittest.mock import patch
from PySide6.QtWidgets import QApplication,QDialog,QPushButton
from PySide6.QtCore import QCoreApplication,QEvent
from core.sequence import Sequence
from core.engine import CoreEngine
from core.primers import Primer
from core.compatibility import content_fingerprint
from ui.cloning_panel import GibsonTab
from tests.test_golden_gate_scarless import dna

class VectorPCRTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def tool(self):
        core=CoreEngine();core.set_sequence(Sequence(name='Vector source',seq=dna(451,600),topology='circular',primers=[Primer(name='Existing F',sequence=dna(451,600)[100:122])]))
        w=GibsonTab(core,lambda:None);w.refresh();self.addCleanup(self.dispose,w);return w
    def dispose(self,w):w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_accept_preserves_source_evidence_and_uses_direct_linear_product(self):
        w=self.tool();before=copy.deepcopy(w.core.sequence.to_dict());fingerprint=content_fingerprint(w.gibson.source())
        product=Sequence(name='Reviewed vector PCR',seq=w.core.seq_str[100:500],topology='linear');product.file_metadata['pcr_review']={'generated_test':True}
        w.gibson.use_vector_pcr_product(product,fingerprint)
        self.assertEqual(w._lin_mode.currentIndex(),4);self.assertEqual(w._preparation.currentIndex(),0)
        self.assertEqual(w.gibson._vector()[0].seq,product.seq)
        self.assertEqual(w.gibson.source().file_metadata['pcr_review'],product.file_metadata['pcr_review'])
        self.assertEqual(w.core.sequence.to_dict(),before);self.assertIsNot(w.gibson.source(),product)
    def test_stale_source_rejects_product(self):
        w=self.tool();key=content_fingerprint(w.gibson.source());w.core.sequence.seq=('C' if w.core.seq_str[0]=='A' else 'A')+w.core.seq_str[1:]
        with self.assertRaisesRegex(ValueError,'source changed'):w.gibson.use_vector_pcr_product(Sequence(seq='ACGT'*40),key)
        self.assertIsNone(w.gibson.vector)
    def test_vector_tab_pcr_choice_designs_both_pairs_for_selected_replacement(self):
        w=self.tool();before=copy.deepcopy(w.core.sequence.to_dict())
        w.gibson.vector_preparation.setCurrentIndex(1)
        w._lin_mode.setCurrentIndex(3);w._replace_start.setValue(201);w._replace_end.setValue(260)
        payload=dna(453,100);w._insert.text.setPlainText(payload);w._overlap_tm.setValue(20)
        w._workflow.preview()
        self.assertEqual(w._preparation.currentIndex(),1)
        self.assertIsNotNone(w._workflow._product,w._result.toPlainText())
        self.assertEqual(w._workflow._product.seq,w.core.seq_str[:200]+payload+w.core.seq_str[260:])
        self.assertEqual(len(w.gibson.plan.primers),4)
        self.assertTrue(w.gibson.plan.components[0].pcr)
        w._preparation.setCurrentIndex(0);self.assertEqual(w.gibson.vector_preparation.currentIndex(),0)
        self.assertIsNone(w.gibson.plan)
        self.assertEqual(w.core.sequence.to_dict(),before)
    def test_prepared_vector_and_tailed_insert_assemble_without_duplicate_tails(self):
        w=self.tool();before=copy.deepcopy(w.core.sequence.to_dict());backbone=w.core.seq_str[100:500]
        product=Sequence(name='Vector PCR',seq=backbone,topology='linear')
        w.gibson.use_vector_pcr_product(product,content_fingerprint(w.gibson.source()))
        payload=dna(452,80)
        w._insert.text.setPlainText(backbone[-20:]+payload+backbone[:20])
        w._insert.gibson_pcr.setChecked(False);w._overlap_tm.setValue(20)
        w._workflow.preview()
        self.assertIsNotNone(w._workflow._product,w._result.toPlainText())
        self.assertEqual(w._workflow._product.seq,backbone+payload)
        self.assertEqual(len(w._workflow._product),480)
        self.assertFalse(w.gibson.plan.primers)
        self.assertEqual(w.core.sequence.to_dict(),before)
    def test_circular_or_single_stranded_product_rejected(self):
        w=self.tool();key=content_fingerprint(w.gibson.source())
        for circular,single in [(True,False),(False,True)]:
            s=Sequence(seq='ACGT'*40,topology='circular' if circular else 'linear')
            if single:s.file_metadata['strandedness']='single'
            with self.assertRaises(ValueError):w.gibson.use_vector_pcr_product(s,key)
    def test_dialog_exposes_saved_and_custom_primers_and_cancel_is_non_destructive(self):
        w=self.tool();before=copy.deepcopy(w.core.sequence.to_dict());old=w.gibson.source()
        def inspect(dialog):
            self.assertEqual(dialog._fwd_combo.itemText(1),'Existing F  →')
            self.assertEqual(dialog._fwd_combo.itemText(0),'(custom)')
            self.assertTrue(any(b.text()=='Use PCR Product as Vector' for b in dialog.findChildren(QPushButton)))
            self.assertIsNot(dialog.core,w.core);dialog.reject();return QDialog.Rejected
        with patch('ui.pcr_window.PCRWindow.exec',inspect):w.gibson.amplify_vector()
        self.assertIs(w.gibson.source(),old);self.assertEqual(w.core.sequence.to_dict(),before)
