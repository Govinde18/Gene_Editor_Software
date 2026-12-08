"""Designed primer snapshots validate tail partition and template-end evidence."""
import unittest,copy
from unittest.mock import Mock,patch
from types import SimpleNamespace
from core.designed_primer_review import primer_review
from core.primers import reverse_complement

class DesignedPrimerReviewTests(unittest.TestCase):
    def primer(self,anneal='ACGTCAGGCTAAGCTAACGT',tail='GCGGCCGC'):
        return SimpleNamespace(name='Generated primer',sequence=tail+anneal,overlap_region=tail,annealing_region=anneal,tm_annealing=60.25,tm_full=72.5)
    def test_forward_tail_partition_uses_selected_template_numbering(self):
        p=self.primer();before=copy.deepcopy(vars(p));template=p.annealing_region+'G'*40
        e=primer_review(p,'Oriented donor',template,1)
        self.assertEqual(e['start'],0);self.assertEqual(e['end'],20);self.assertEqual(e['reference'],p.annealing_region)
        self.assertEqual(e['full'],e['tail']+e['annealing']);self.assertEqual(vars(p),before)
        self.assertIn('not the initial template-annealing temperature',e['details'])
        self.assertIn('rather than original source-file numbering',e['details'])
    def test_reverse_binds_template_end_but_oligo_stays_five_to_three(self):
        p=self.primer();template='G'*40+reverse_complement(p.annealing_region)
        e=primer_review(p,'Reverse-oriented donor',template,-1)
        self.assertEqual((e['start'],e['end']),(40,60));self.assertEqual(e['reference'],template[-20:]);self.assertEqual(e['full'],p.sequence)
    def test_missing_template_retains_explicit_no_coordinate_evidence(self):
        e=primer_review(self.primer());self.assertIsNone(e['start']);self.assertIn('No template-coordinate evidence',e['details'])
    def test_mismatched_or_invalid_evidence_is_rejected(self):
        p=self.primer()
        for template,strand in [('C'*80,1),(p.annealing_region,0),('N'*80,1),('ACGT',1)]:
            with self.assertRaises(ValueError):primer_review(p,'Invalid',template,strand)
        p.sequence='AAAA'+p.sequence
        with self.assertRaises(ValueError):primer_review(p)
    def test_empty_tail_is_preserved_and_temperature_must_be_finite(self):
        p=self.primer(tail='');e=primer_review(p);self.assertEqual(e['tail'],'');self.assertIn('Added 5′ tail (0 nt): None',e['details'])
        p.tm_full=float('nan')
        with self.assertRaises(ValueError):primer_review(p)

    def test_pair_contexts_validate_plan_order_and_reject_wrong_templates(self):
        from core.designed_primer_review import paired_template_contexts
        f=self.primer();r=self.primer();template=f.annealing_region+'G'*40+reverse_complement(r.annealing_region)
        contexts=paired_template_contexts([f,r],[('Prepared',template)])
        self.assertEqual([v[2] for v in contexts],[1,-1])
        with self.assertRaises(ValueError):paired_template_contexts([f],[('Prepared',template)])
        with self.assertRaises(ValueError):paired_template_contexts([f,r],[('Wrong','C'*80)])

class DesignedPrimerDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import os
        os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def test_read_only_dialog_uses_snapshot_and_linked_template_selection(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        p=DesignedPrimerReviewTests().primer();template='G'*40+reverse_complement(p.annealing_region)
        d=CloningPrimerDialog(p,'Prepared template',template,-1);self.addCleanup(d.close)
        self.assertTrue(d.details.isReadOnly());self.assertEqual(d.evidence['full'],p.sequence)
        self.assertEqual(d.binding.map._selection,(40,60));d.binding.views.setCurrentIndex(1);self.app.processEvents()
        self.assertEqual(d.binding.viewer.get_selected_text(),template[40:60])
        before=d.details.toPlainText();p.name='Changed original';p.sequence='AAAA'
        self.assertEqual(d.details.toPlainText(),before);self.assertEqual(d.evidence['name'],'Generated primer')

    def test_duplex_uses_captured_partition_on_both_strands(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest
        for strand in (1,-1):
            p=DesignedPrimerReviewTests().primer()
            template=p.annealing_region+'G'*40 if strand==1 else 'G'*40+reverse_complement(p.annealing_region)
            before=copy.deepcopy(vars(p));d=CloningPrimerDialog(p,'Prepared template',template,strand)
            self.addCleanup(d.deleteLater);self.addCleanup(d.close)
            self.assertEqual(d.tabs.tabText(d.tabs.currentIndex()),'Primer Duplex')
            self.assertEqual([b.state for b in d.duplex.bases],['unpaired']*8+['match']*20)
            self.assertEqual([b.position for b in d.duplex.bases[8:]],list(range(20)) if strand==1 else list(range(59,39,-1)))
            QTest.keyClick(d.duplex,Qt.Key_Home)
            for _ in range(7):QTest.keyClick(d.duplex,Qt.Key_Right,Qt.ShiftModifier)
            self.assertTrue(d.copy_selection.isEnabled());self.assertIn('8 primer bases',d.selection_status.text())
            clipboard=Mock()
            with patch('ui.cloning_primer_dialog.QApplication.clipboard',return_value=clipboard):d.copy_selection.click()
            clipboard.setText.assert_called_once_with(p.overlap_region)
            QTest.keyClick(d.duplex,Qt.Key_Escape)
            self.assertFalse(d.copy_selection.isEnabled());self.assertEqual(vars(p),before)

    def test_without_template_retains_details_without_invented_duplex(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        d=CloningPrimerDialog(DesignedPrimerReviewTests().primer())
        self.addCleanup(d.deleteLater);self.addCleanup(d.close)
        self.assertFalse(hasattr(d,'duplex'));self.assertEqual(d.tabs.tabText(0),'Primer Details')

    def test_empty_tail_and_snapshot_change_do_not_rewrite_duplex(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        p=DesignedPrimerReviewTests().primer(tail='');d=CloningPrimerDialog(p,'Prepared',p.annealing_region)
        self.addCleanup(d.deleteLater);self.addCleanup(d.close)
        self.assertTrue(all(b.state=='match' for b in d.duplex.bases))
        bases=d.duplex.bases;p.sequence='AAAA';p.annealing_region='AAAA'
        self.assertEqual(d.duplex.bases,bases);self.assertEqual(len(d.duplex.bases),20)

if __name__=='__main__':unittest.main()
