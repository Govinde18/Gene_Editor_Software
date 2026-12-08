"""Interaction, recovery and complete evidence output for the new workflows."""
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import unittest,tempfile
from pathlib import Path
from unittest.mock import patch
from core.sequence import Sequence


from expansion_ui_support import ExpansionUIFixture

class ExpansionTraceUITests(ExpansionUIFixture):
    def test_split_view_is_linked_persistent_and_does_not_edit_dna(self):
        from ui.main_window import NAV_SEQ,NAV_FEAT
        from ui.view_state import capture_display,restore_display
        w=self.window();tab=w.new_tab(sequence=Sequence(name='fixture',seq='ACGT'*60));tab.core._set_dirty(False)
        tab.set_split_view(True);tab.set_nav(NAV_SEQ)
        self.assertFalse(tab.map.isHidden());self.assertFalse(tab.seq_viewer.isHidden());self.assertFalse(tab.core.dirty)
        saved=capture_display(tab);self.assertTrue(saved['split_view']);tab.set_split_view(False);restore_display(tab,saved)
        self.assertTrue(tab._split_view);tab.set_nav(NAV_FEAT);self.assertTrue(tab._left_split.isHidden())

    def test_trace_cancel_close_undo_save_all_and_native_reopen(self):
        from PySide6.QtWidgets import QMessageBox
        from core.chromatogram import load_chromatogram
        w=self.window();trace=self.trace(w);trace.call.setCurrentText('T');trace.canvas.goto(1);trace.correct()
        self.assertTrue(trace.dirty);self.assertIn(trace,w._modified_documents());self.assertEqual(trace.trace.sequence,'ATGT')
        with patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.Cancel):self.assertFalse(trace.close())
        self.assertFalse(trace._closed_document);trace.step(-1);self.assertFalse(trace.dirty);trace.step(1)
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'edited.ggetrace'
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(str(path),'')):self.assertTrue(w._save_all())
            self.assertFalse(trace.dirty);self.assertEqual(load_chromatogram(path).sequence,'ATGT')

    def test_trace_periodic_checkpoint_survives_session_and_restore(self):
        from core.recovery import RecoveryStore
        w=self.window();trace=self.trace(w);trace.call.setCurrentText('T');trace.correct()
        with tempfile.TemporaryDirectory() as folder:
            manager=w.enable_recovery(folder,review=False);self.assertTrue(manager.write_document(trace));manager.timer.stop();manager.store.close()
            reader=RecoveryStore(folder)
            try:
                entries=reader.discover();self.assertEqual(len(entries),1);record,data=reader.read(entries[0]);self.assertEqual(data['kind'],'trace');self.assertEqual(record.sequence,'TCGT')
                restored=w._show_trace(record=record,recovered=True);self.assertTrue(restored.dirty);self.assertEqual(restored.trace.channels,trace.trace.channels)
            finally:reader.close(clean=True);manager.store.close(clean=True);w._recovery=None


if __name__=='__main__':unittest.main()
