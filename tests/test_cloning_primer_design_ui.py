"""Cloning design review, draft options and atomic primer installation."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QDialog,QTableWidgetItem
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer
from tests.test_cloning_interface import dna
from ui.cloning_panel import CloningPanel

class CloningPrimerDesignUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def panel(self):
        c=CoreEngine();c.set_sequence(Sequence(name='Generated vector',seq=dna(),topology='circular'))
        p=CloningPanel(c);p.refresh();self.addCleanup(p.close);return c,p
    def plan(self,p,method=None):
        g=method or p._gibson;g._insert.text.setPlainText(dna(351,130));g._workflow.preview();self.assertTrue(g._workflow.assemble_button.isEnabled());return g
    def test_all_homology_methods_attach_valid_template_contexts_and_read_only_review(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        from core.designed_primer_review import primer_review
        c,p=self.panel()
        for g in [p._gibson,p._in_fusion,p._nebuilder]:
            self.plan(p,g);self.assertTrue(g._primer_details.isEnabled())
            for primer,context in zip(g._planned_primers,g._primer_contexts):self.assertIsNotNone(primer_review(primer,*context)['start'])
            seen=[]
            with patch.object(CloningPrimerDialog,'exec',new=lambda d:seen.append(d.evidence) or 0):g._inspect_designed(1)
            self.assertEqual(seen[0]['strand'],-1);self.assertEqual(seen[0]['template'],dna(351,130))
            g._preparation.setCurrentIndex(1);g._allocation.setCurrentIndex(1);g._workflow.preview()
            self.assertEqual(len(g._planned_primers),4);self.assertEqual(g._primer_contexts[0][0],c.sequence.name)
    def test_options_cancel_preserves_product_and_accept_recalculates(self):
        from ui.homology_options_dialog import HomologyOptionsDialog
        c,p=self.panel();g=self.plan(p);before=g._workflow._product
        with patch.object(HomologyOptionsDialog,'exec',return_value=QDialog.Rejected):g._choose_primers()
        self.assertIs(g._workflow._product,before)
        def choose(d):
            d.controls['_overlap'].setValue(25);d.custom_lengths.setChecked(True);d.junctions.cellWidget(0,1).setValue(22);d.junctions.cellWidget(1,1).setValue(27);return QDialog.Accepted
        with patch.object(HomologyOptionsDialog,'exec',new=choose):g._choose_primers()
        self.assertEqual(g._overlap.value(),25);self.assertEqual(g._junction_lengths.text(),'22,27')
        self.assertIsNot(g._workflow._product,before);self.assertTrue(g._workflow.assemble_button.isEnabled())
    def test_atomic_add_keeps_design_and_names_available_and_reports_correct_count(self):
        c,p=self.panel();g=self.plan(p);product=g._workflow._product;g._primers.item(0,0).setText('Chosen name')
        comments=product.comments;self.assertIn('Assembly boundary review',comments)
        with patch('ui.cloning_panel.QMessageBox.information') as message:g._add_primers()
        self.assertIn('Added 2 primers',message.call_args.args[2]);self.assertEqual(len(c.sequence.primers),2)
        self.assertEqual(c.sequence.primers[0].name,'Chosen name');self.assertTrue(g._primer_details.isEnabled())
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())
        self.assertIn('Assembly boundary review',product.comments);self.assertIn('Chosen name',product.comments)
        c.undo();self.assertEqual(c.sequence.primers,[]);self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())
    def test_unannounced_dna_change_cannot_be_hidden_by_primer_event(self):
        c,p=self.panel();g=self.plan(p);c.sequence.seq='N'+c.seq_str[1:];c.emit('primers_changed',c.sequence.primers)
        self.assertIsNone(g._workflow._product);self.assertEqual(g._planned_primers,[]);self.assertFalse(g._primer_details.isEnabled())
    def test_golden_gate_design_contexts_and_details(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        c,p=self.panel();g=p._gg;g._input_mode.setCurrentIndex(1)
        g._table.setRowCount(0)
        for name,seq,left,right in [('A',dna(354,100),'AATG','GCTT'),('B',dna(355,110),'GCTT','AATG')]:
            g._add_row();r=g._table.rowCount()-1
            for col,value in enumerate((name,seq,left,right)):g._table.setItem(r,col,QTableWidgetItem(value))
        g._workflow.preview();self.assertTrue(g._workflow.assemble_button.isEnabled());self.assertEqual(len(g._planned_primers),4)
        seen=[]
        with patch.object(CloningPrimerDialog,'exec',new=lambda d:seen.append(d.evidence) or 0):g._inspect_designed(3)
        self.assertEqual(seen[0]['template_name'],'B');self.assertEqual(seen[0]['strand'],-1)
        g._table.item(0,1).setText(dna(356,100));self.assertEqual(g._planned_primers,[]);self.assertFalse(g._primer_details.isEnabled())

    def test_chemistry_change_still_invalidates_after_primer_event(self):
        c,p=self.panel();g=self.plan(p);c.sequence.chemistry=dict(c.sequence.chemistry,dam='yes')
        c.emit('primers_changed',c.sequence.primers);self.assertIsNone(g._workflow._product)

if __name__=='__main__':unittest.main()
