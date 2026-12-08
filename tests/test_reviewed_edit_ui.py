"""Actual viewing-mode keys request review; cancellation and stale targets are safe."""
import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from unittest.mock import patch
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.sequence_viewer import SequenceViewer
from ui.insert_bases_dialog import InsertBasesDialog


class ReviewedEditUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.core=CoreEngine();self.core.set_sequence(Sequence(name='Generated review',seq='AACCGGTT',topology='linear'))
        self.viewer=SequenceViewer(self.core);self.viewer.set_core(self.core);self.viewer.set_sequence(self.core.sequence)
        self.core.subscribe('sequence_edited',lambda source,command:self.viewer.sequence_edited(command.position))
        self.viewer.resize(950,600);self.viewer.show();self.app.processEvents();self.canvas=self.viewer.canvas();self.canvas.setFocus()
    def tearDown(self):
        self.viewer.close();self.viewer.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    @staticmethod
    def approve(dialog):dialog.accept();return dialog.result()

    def test_read_mode_typing_reviews_seed_and_undo_is_one_step(self):
        self.canvas.set_caret(2)
        def approve(dialog):
            self.assertEqual(dialog.text.toPlainText(),'A');self.assertEqual(self.core.seq_str,'AACCGGTT')
            dialog.text.setPlainText('ACGT');dialog.accept();return dialog.result()
        with patch.object(InsertBasesDialog,'exec',approve):QTest.keyClick(self.canvas,Qt.Key_A)
        self.assertEqual(self.core.seq_str,'AAACGTCCGGTT');self.assertFalse(self.viewer.is_edit_mode())
        self.core.undo();self.assertEqual(self.core.seq_str,'AACCGGTT');self.assertFalse(self.core.can_undo)
        self.core.redo();self.assertEqual(self.core.seq_str,'AAACGTCCGGTT')

    def test_cancel_typing_and_delete_do_not_modify_document(self):
        self.canvas.select_range(2,6);before=self.core.sequence.to_dict()
        with patch.object(InsertBasesDialog,'exec',return_value=QDialog.Rejected):
            QTest.keyClick(self.canvas,Qt.Key_A);QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.core.sequence.to_dict(),before);self.assertFalse(self.core.can_undo)

    def test_read_mode_delete_and_backspace_review_actual_bases(self):
        self.canvas.set_caret(3)
        with patch.object(InsertBasesDialog,'exec',self.approve):QTest.keyClick(self.canvas,Qt.Key_Backspace)
        self.assertEqual(self.core.seq_str,'AACGGTT');self.core.undo()
        self.canvas.select_range(2,6)
        with patch.object(InsertBasesDialog,'exec',self.approve):QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.core.seq_str,'AATT');self.core.undo();self.assertEqual(self.core.seq_str,'AACCGGTT')

    def test_reverse_complement_fasta_and_n_insertion(self):
        self.canvas.set_caret(8)
        with patch.object(InsertBasesDialog,'exec',self.approve):self.assertTrue(self.viewer.review_bases('>donor\nAAGC',reverse=True))
        self.assertEqual(self.core.seq_str,'AACCGGTTGCTT');self.core.undo()
        def approve_ns(dialog):dialog.n_mode.setChecked(True);dialog.n_count.setValue(3);dialog.accept();return dialog.result()
        with patch.object(InsertBasesDialog,'exec',approve_ns):self.assertTrue(self.viewer.review_bases())
        self.assertEqual(self.core.seq_str,'AACCGGTTNNN')

    def test_invalid_input_disables_apply_and_stale_selection_rejects(self):
        dialog=InsertBasesDialog(self.viewer,'AC!G')
        self.assertFalse(dialog.apply_button.isEnabled());dialog.accept();self.assertIsNone(dialog.plan)
        dialog.text.setPlainText('ACGT');dialog.refresh();self.assertTrue(dialog.apply_button.isEnabled())
        self.canvas.set_caret(3);dialog.accept();self.assertIsNone(dialog.plan);self.assertIn('selection changed',dialog.summary.text())
        self.assertEqual(self.core.seq_str,'AACCGGTT')

    def test_color_change_while_dialog_open_rejects_plan(self):
        dialog=InsertBasesDialog(self.viewer,'ACGT')
        self.core.sequence.dna_colors=[dict(start=0,end=2,color='#ff0000')]
        dialog.accept();self.assertIsNone(dialog.plan);self.assertFalse(self.core.can_undo)

    def test_explicit_edit_mode_keeps_direct_typing(self):
        self.viewer.toggle_edit_mode();self.canvas.set_caret(2)
        with patch.object(InsertBasesDialog,'exec',side_effect=AssertionError('Direct editing must not open a review')):QTest.keyClick(self.canvas,Qt.Key_T)
        self.assertEqual(self.core.seq_str,'AATCCGGTT');self.core.undo();self.assertEqual(self.core.seq_str,'AACCGGTT')

    def test_read_only_preview_never_opens_review(self):
        self.viewer.set_core(None)
        with patch.object(InsertBasesDialog,'exec',side_effect=AssertionError('Read-only preview')):
            QTest.keyClick(self.canvas,Qt.Key_A);self.assertFalse(self.viewer.review_bases('ACGT'))
        self.assertEqual(self.core.seq_str,'AACCGGTT')

    def test_feature_delete_removes_annotation_before_dna(self):
        feature=Feature(name='annotation',start=2,end=6);self.core.sequence.features=[feature];self.viewer.annotations_changed();self.canvas.select_feature(feature)
        with patch.object(InsertBasesDialog,'exec',side_effect=AssertionError('Annotation deletion needs no DNA review')):QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.core.seq_str,'AACCGGTT');self.assertFalse(self.core.sequence.features)
        self.core.undo();self.assertEqual(len(self.core.sequence.features),1)


if __name__=='__main__':unittest.main()
