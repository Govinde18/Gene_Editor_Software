"""Draft primer choices remain separate until the user accepts them."""
import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QDialog
from core.engine import CoreEngine
from core.sequence import Sequence
from ui.cloning_panel import GibsonTab
from ui.homology_options_dialog import HomologyOptionsDialog

class HomologyOptionsDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def owner(self):
        core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*100,topology='circular'))
        owner=GibsonTab(core,lambda:None);self.addCleanup(owner.close);return owner
    def test_cancel_leaves_parent_options_unchanged(self):
        owner=self.owner();d=HomologyOptionsDialog(owner);self.addCleanup(d.close)
        d.controls['_overlap'].setValue(31);d.controls['_tm'].setValue(65);d.reject()
        self.assertEqual(owner._overlap.value(),20);self.assertEqual(owner._tm.value(),60)
    def test_invalid_ranges_and_split_preparation_require_review(self):
        owner=self.owner();d=HomologyOptionsDialog(owner);self.addCleanup(d.close)
        d.controls['_min_anneal'].setValue(35);d.controls['_max_anneal'].setValue(20);d.accept();self.assertNotEqual(d.result(),QDialog.Accepted)
        d.controls['_min_anneal'].setValue(18);d.controls['_max_anneal'].setValue(30)
        d.controls['_allocation'].setCurrentIndex(1);d.accept();self.assertIn('PCR amplify vector',d.validation.text())
        d.controls['_preparation'].setCurrentIndex(1);d.controls['_junction_lengths'].setText('20');d.accept();self.assertIn('2 junction lengths',d.validation.text())
        d.controls['_junction_lengths'].setText('20,25');d.accept();self.assertEqual(d.result(),QDialog.Accepted)
        self.assertEqual(d.values()['_junction_lengths'],'20,25');self.assertEqual(owner._junction_lengths.text(),'')

    def test_named_junction_grid_updates_only_the_draft(self):
        owner=self.owner();d=HomologyOptionsDialog(owner);self.addCleanup(d.close)
        self.assertEqual(d.junctions.rowCount(),2);d.custom_lengths.setChecked(True)
        d.junctions.cellWidget(0,1).setValue(22);d.junctions.cellWidget(1,1).setValue(27)
        self.assertEqual(d.values()['_junction_lengths'],'22,27');self.assertEqual(owner._junction_lengths.text(),'')
        d.custom_lengths.setChecked(False);self.assertEqual(d.values()['_junction_lengths'],'')
        d.controls['_overlap'].setValue(24);self.assertEqual(d.junctions.cellWidget(0,1).value(),24)

if __name__=='__main__':unittest.main()
