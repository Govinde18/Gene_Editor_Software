"""Crash/session isolation, atomic recovery writes, and safe reviewed restores."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import json
import subprocess
import sys
import unittest
import uuid
from contextlib import contextmanager
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from core.recovery import RecoveryStore
from core.sequence import Sequence
from core.protein import ProteinRecord


class RecoveryStoreTests(unittest.TestCase):
    def test_active_session_is_excluded_then_closed_session_is_available(self):
        with TemporaryDirectory() as root:
            first=RecoveryStore(root);second=RecoveryStore(root)
            try:
                first.write(uuid.uuid4().hex,"dna",Sequence(name="recover",seq="ACGT").to_dict())
                self.assertEqual(second.discover(),[])
                first.close()
                entries=second.discover();self.assertEqual(len(entries),1)
                record,data=second.read(entries[0]);self.assertEqual(record.seq,"ACGT")
                self.assertEqual(data["kind"],"dna")
            finally:first.close();second.close(clean=True)

    def test_last_good_copy_survives_failed_replacement_and_clean_shutdown_is_scoped(self):
        with TemporaryDirectory() as root:
            first=RecoveryStore(root);second=RecoveryStore(root);identifier=uuid.uuid4().hex
            try:
                target=first.write(identifier,"protein",asdict(ProteinRecord(sequence="MKK")))
                before=target.read_bytes()
                with patch("core.protein.os.replace",side_effect=OSError("locked")):
                    with self.assertRaises(OSError):first.write(identifier,"protein",asdict(ProteinRecord(sequence="MAA")))
                self.assertEqual(target.read_bytes(),before)
                self.assertEqual(len(list(first.folder.glob("*.json"))),1)
                second.close(clean=True);self.assertTrue(target.exists())
                with self.assertRaises(ValueError):first.remove("../other")
            finally:first.close();second.close()

    def test_dead_process_lock_does_not_hide_crashed_work(self):
        with TemporaryDirectory() as root:
            code="import os,sys,uuid; from core.recovery import RecoveryStore; from core.sequence import Sequence; s=RecoveryStore(sys.argv[1]); s.write(uuid.uuid4().hex,'dna',Sequence(name='crashed',seq='ACGT').to_dict()); os._exit(0)"
            subprocess.run([sys.executable,"-c",code,root],check=True,timeout=20)
            store=RecoveryStore(root)
            try:self.assertEqual([entry.name for entry in store.discover()],["crashed"])
            finally:store.close(clean=True)

    def test_corrupt_copy_is_reported_and_kept(self):
        with TemporaryDirectory() as root:
            first=RecoveryStore(root);path=first.folder/(uuid.uuid4().hex+".json");path.write_text("broken json");first.close()
            store=RecoveryStore(root)
            try:
                entries=store.discover();self.assertEqual(len(entries),1)
                self.assertTrue(entries[0].error);self.assertTrue(path.exists())
            finally:store.close(clean=True)


class RecoveryUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    @contextmanager
    def window(self,root):
        from ui.main_window import MainWindow
        window=MainWindow();manager=window.enable_recovery(root,review=False)
        try:yield window,manager
        finally:manager.finish();window.deleteLater()

    def test_checkpoint_export_and_save_lifecycle(self):
        with TemporaryDirectory() as root,self.window(root) as (window,manager):
            window.core.new_sequence("unsaved","ACGTACGT","linear")
            manager.checkpoint();self.assertEqual(len(list(manager.store.folder.glob("*.json"))),1)
            window.core.save_fasta(str(Path(root)/"export.fa"))
            self.assertEqual(len(list(manager.store.folder.glob("*.json"))),1)
            window.core.save(str(Path(root)/"saved.gge"))
            self.assertEqual(list(manager.store.folder.glob("*.json")),[])
            manager.finish()

    def test_review_restores_dna_protein_metadata_and_keeps_original_files(self):
        from PySide6.QtWidgets import QDialog
        from core.features import Feature
        from core.primers import Primer
        with TemporaryDirectory() as root,self.window(root) as (window,manager):
            original=Path(root)/"original.dna";original.write_bytes(b"preserve original")
            first=RecoveryStore(root)
            dna=Sequence(name="DNA recovery",seq="ACGT"*10,
                features=[Feature(name="feature",start=3,end=12),Feature(type="primer_bind",name="deleted primer",start=20,end=28)],
                primers=[Primer(name="primer",sequence="ACGTACGT",start=4,end=12)])
            dna.dna_colors=[{"start":3,"end":9,"strand":1,"color":"#e04466"}]
            dna.primers[0].compute_tm()
            old=first.write(uuid.uuid4().hex,"dna",dna.to_dict(),str(original))
            first.write(uuid.uuid4().hex,"protein",asdict(ProteinRecord(name="protein recovery",sequence="MKK",notes="retain notes")))
            first.close()
            with patch("ui.recovery_manager.RecoveryDialog.exec",return_value=QDialog.Accepted):manager.review()
            tab=next(window._tabs.widget(i) for i in range(window._tabs.count()) if window._tabs.widget(i).core.sequence is not None)
            self.assertIsNone(tab.core.file_path);self.assertTrue(tab.core.dirty)
            self.assertEqual(tab.core.sequence.to_dict(),dna.to_dict())
            self.assertEqual(window._protein_windows[0].document.record.notes,"retain notes")
            self.assertTrue(window._protein_windows[0].document.dirty)
            self.assertIsNone(window._protein_windows[0].document.path)
            self.assertEqual(original.read_bytes(),b"preserve original")
            self.assertFalse(old.exists());self.assertEqual(len(list(manager.store.folder.glob("*.json"))),2)
            manager.finish()

    def test_failed_restored_checkpoint_keeps_original_recovery_copy(self):
        from PySide6.QtWidgets import QDialog
        with TemporaryDirectory() as root,self.window(root) as (window,manager):
            first=RecoveryStore(root);old=first.write(uuid.uuid4().hex,"dna",Sequence(seq="ACGT").to_dict());first.close()
            with patch("ui.recovery_manager.RecoveryDialog.exec",return_value=QDialog.Accepted), \
                 patch.object(manager.store,"write",side_effect=OSError("disk full")):
                manager.review()
            self.assertTrue(old.exists());manager.finish()

    def test_cancel_close_keeps_copy_and_discard_close_removes_it(self):
        from PySide6.QtWidgets import QMessageBox
        with TemporaryDirectory() as root,self.window(root) as (window,manager):
            window.core.new_sequence("unsaved","ACGT","linear")
            manager.checkpoint();path=next(manager.store.folder.glob("*.json"))
            with patch("ui.main_window.QMessageBox.question",return_value=QMessageBox.Cancel):
                window._close_tab(window._tabs.currentIndex())
            self.assertTrue(path.exists());self.assertTrue(manager.timer.isActive())
            with patch("ui.main_window.QMessageBox.question",return_value=QMessageBox.Discard):
                window._close_tab(window._tabs.currentIndex())
            self.assertFalse(path.exists());manager.finish()

    def test_protein_save_and_confirmed_close_remove_only_their_checkpoint(self):
        from dataclasses import replace
        from PySide6.QtWidgets import QMessageBox
        with TemporaryDirectory() as root,self.window(root) as (window,manager):
            workspace=window._show_protein(ProteinRecord(sequence="MKK"))
            manager.checkpoint();path=next(manager.store.folder.glob("*.json"))
            with patch("ui.protein_workspace.QMessageBox.question",return_value=QMessageBox.Cancel):
                self.assertFalse(workspace.close())
            self.assertTrue(path.exists())
            self.assertTrue(workspace._save_to(Path(root)/"protein.ggp"));self.assertFalse(path.exists())
            workspace.document.update(replace(workspace.document.record,sequence="MAA"));manager.checkpoint()
            path=next(manager.store.folder.glob("*.json"))
            with patch("ui.protein_workspace.QMessageBox.question",return_value=QMessageBox.Discard):workspace.close()
            self.assertFalse(path.exists())

    def test_corrupt_review_row_cannot_be_restored(self):
        from ui.recovery_manager import RecoveryDialog
        from core.recovery import RecoveryEntry
        from PySide6.QtCore import Qt
        dialog=RecoveryDialog([RecoveryEntry(Path("invalid.json"),"Invalid copy","unknown","","","Cannot read JSON")])
        self.addCleanup(dialog.deleteLater)
        dialog.table.item(0,0).setCheckState(Qt.Checked)
        self.assertFalse(dialog.restore_button.isEnabled())
        dialog.accept();self.assertEqual(dialog.result(),0)


if __name__=="__main__":unittest.main()
