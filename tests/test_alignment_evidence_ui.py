import os,unittest,tempfile
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from pathlib import Path
from unittest.mock import patch
from alignment_evidence_fixtures import evidence,STOCKHOLM


class EvidenceUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def workspace(self,data=None):
        from ui.alignment_workspace import AlignmentWorkspace
        w=AlignmentWorkspace(data or evidence());self.addCleanup(self.cleanup,w);return w
    def cleanup(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w._close_approved=True;w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_inspector_distinguishes_low_unknown_gap_and_original_coordinates(self):
        w=self.workspace();w.describe(0,1);self.assertIn('Phred quality: 5',w.details.toPlainText());self.assertIn('Source position: 3 / 8',w.details.toPlainText())
        w.describe(0,4);self.assertIn('unknown',w.details.toPlainText());w.describe(0,2);self.assertIn('not applicable to a gap',w.details.toPlainText())
        w.describe(1,0);self.assertIn('reverse',w.details.toPlainText());self.assertIn('Source position: 8 / 10',w.details.toPlainText())
    def test_selected_column_evidence_survives_deferred_width_reflow(self):
        w=self.workspace();w.show();w.quality.setChecked(True)
        w.start.setValue(2);w.end.setValue(2);w.select_range();w._reflow();self.app.processEvents()
        self.assertIn('Phred quality: 5',w.details.toPlainText())
        self.assertEqual((w.start.value(),w.end.value()),(2,2))
        w.start.setValue(5);w.end.setValue(5);w.select_range();w._reflow();self.app.processEvents()
        self.assertIn('unknown',w.details.toPlainText())

    def test_low_quality_marks_do_not_change_scores_or_document(self):
        import copy
        from PySide6.QtGui import QTextCharFormat
        w=self.workspace();before=copy.deepcopy(w.data);w.show();w.quality.setChecked(True);w.colors.rehighlight();self.app.processEvents()
        line=next(line for line,(row,left,prefix) in w._lines.items() if row==0);formats=w.text.document().findBlockByNumber(line).layout().formats()
        self.assertTrue(any(r.format.underlineStyle()==QTextCharFormat.WaveUnderline for r in formats));self.assertEqual(w.data,before)
    def test_cancelled_loss_review_keeps_destination_and_native_save_state(self):
        from PySide6.QtWidgets import QMessageBox
        w=self.workspace()
        with tempfile.TemporaryDirectory() as folder:
            native=Path(folder)/'saved.ggealign'
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(str(native),'')):self.assertTrue(w.save())
            path=Path(folder)/'export.afa';path.write_text('original')
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(str(path),'')),patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.No):w.export()
            self.assertEqual(path.read_text(),'original');self.assertFalse(w.document.dirty)
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(str(path),'')),patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.Yes):w.export()
            self.assertIn('>forward',path.read_text());self.assertFalse(w.document.dirty)
    def test_stockholm_inspector_and_saved_evidence_controls(self):
        from core.alignment_io import read_alignment
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'source.sto';path.write_text(STOCKHOLM);w=self.workspace(read_alignment(path));w.describe(0,0);text=w.details.toPlainText();self.assertIn('File ID: SyntheticFamily',text);self.assertIn('Residue PP: 9',text);self.assertIn('not a Phred score',text)
            w.evidence.setChecked(False);saved=Path(folder)/'saved.ggealign'
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(str(saved),'')):self.assertTrue(w.save())
            other=self.workspace(read_alignment(saved));self.assertFalse(other.evidence.isChecked());self.assertTrue(other.details.isHidden())
    def test_legacy_import_recovery_is_reviewed_unsaved_and_preserves_source(self):
        import json
        from PySide6.QtWidgets import QMessageBox
        from PySide6.QtCore import QCoreApplication,QEvent
        from ui.main_window import MainWindow
        window=MainWindow()
        try:
            with tempfile.TemporaryDirectory() as folder:
                path=Path(folder)/'legacy.ggealign';data=evidence();data['rows']=['ACGT','ATGT'];path.write_text(json.dumps(data));before=path.read_bytes()
                with patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.No):window.open_path(str(path))
                self.assertEqual(window._alignment_windows,[])
                with patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.Yes):window.open_path(str(path))
                workspace=window._alignment_windows[-1];self.assertIsNone(workspace.document.path);self.assertTrue(workspace.document.dirty);self.assertIn('UNVERIFIED',workspace.details.toPlainText());self.assertFalse(workspace.quality.isEnabled());self.assertEqual(path.read_bytes(),before)
        finally:
            for workspace in window._alignment_windows:workspace._close_approved=True;workspace.close()
            for i in range(window._tabs.count()):window._tabs.widget(i).core._set_dirty(False)
            window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


if __name__=='__main__':unittest.main()
