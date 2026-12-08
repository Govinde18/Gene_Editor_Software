import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
import struct
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from PySide6.QtWidgets import QApplication,QPushButton,QDialog
from PySide6.QtCore import Qt
from core.sequence import Sequence
from core.protein import ProteinRecord,read_protein
from core.commands import InsertCommand
from ui.main_window import MainWindow


class ReleaseWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.window=MainWindow();self.addCleanup(self.window.deleteLater)

    def modified_documents(self):
        self.window.core.new_sequence("one","ACGT","linear");first=self.window.current_tab()
        second=self.window.new_tab(sequence=Sequence(name="two",seq="TTTT"))
        protein=self.window._show_protein(ProteinRecord(name="protein",sequence="MKK"))
        return first,second,protein

    def test_save_all_banner_saves_dna_and_proteins_and_clears_modified_count(self):
        first,second,protein=self.modified_documents()
        self.assertIn("3 documents",self.window._project.modified_label.text())
        self.assertFalse(self.window._project.modified_banner.isHidden())
        with TemporaryDirectory() as folder:
            paths=[str(Path(folder)/name) for name in ("one.gge","two.gge","protein.ggp")]
            with patch("ui.main_window.QFileDialog.getSaveFileName",side_effect=[(path,"") for path in paths]):
                button=next(button for button in self.window._project.modified_banner.findChildren(QPushButton) if button.text()=="Save All")
                button.click()
            self.assertEqual(self.window._modified_documents(),[])
            self.assertTrue(all(Path(path).exists() for path in paths))
            self.assertEqual(read_protein(paths[-1]).sequence,"MKK")
            self.assertTrue(self.window._project.modified_banner.isHidden())

    def test_save_all_cancel_stops_without_marking_remaining_documents_saved(self):
        first,second,protein=self.modified_documents()
        with TemporaryDirectory() as folder:
            with patch("ui.main_window.QFileDialog.getSaveFileName",side_effect=[(str(Path(folder)/"one.gge"),""),("","")]):
                self.assertFalse(self.window._save_all())
        self.assertFalse(first.core.dirty);self.assertTrue(second.core.dirty);self.assertTrue(protein.document.dirty)
        self.assertIn("2 documents",self.window._project.modified_label.text())

    def test_imported_rich_formats_keep_original_bytes_on_save_and_export(self):
        from core.file_io.snapgene_writer import write_snapgene
        from core.file_io.genbank_writer import write_genbank
        with TemporaryDirectory() as folder:
            for extension,writer in (("dna",write_snapgene),("gb",write_genbank)):
                path=Path(folder)/f"original.{extension}";writer(Sequence(name="source",seq="ACGT"*20),str(path))
                if extension=="dna":
                    with path.open("ab") as stream:stream.write(bytes([0x7f])+struct.pack(">I",7)+b"unknown")
                original=path.read_bytes();self.window.open_path(str(path));tab=self.window.current_tab()
                tab.core.do(InsertCommand(0,"AAA"));destination=Path(folder)/f"edited_{extension}.gge"
                with patch("ui.main_window.QFileDialog.getSaveFileName",return_value=(str(destination),"Govinde document (*.gge)")):
                    self.assertTrue(self.window._save(tab))
                self.assertEqual(path.read_bytes(),original);self.assertTrue(destination.exists())
                with patch("ui.main_window.QFileDialog.getSaveFileName",return_value=(str(path),"")), \
                     patch("ui.main_window.QMessageBox.warning"):
                    self.assertFalse(self.window._save_as(tab));self.window._export("dna")
                self.assertEqual(path.read_bytes(),original)

    def test_modified_review_selects_subset_and_can_navigate_to_document(self):
        from ui.modified_documents import ModifiedDocumentsDialog
        first,second,protein=self.modified_documents()
        dialog=ModifiedDocumentsDialog([first,second,protein]);self.addCleanup(dialog.deleteLater)
        dialog.table.item(0,0).setCheckState(Qt.Unchecked);dialog.table.item(2,0).setCheckState(Qt.Unchecked)
        self.assertEqual(dialog.selected_documents(),[second])
        dialog._review_row(2,1);self.assertIs(dialog.target,protein);self.assertEqual(dialog.result(),2)

    def test_support_information_and_about_identify_preview_without_personal_paths(self):
        from core.release import VERSION
        self.window._copy_support_information();data=json.loads(self.app.clipboard().text())
        self.assertEqual(data["version"],VERSION);self.assertEqual(data["channel"],"Preview")
        self.assertNotIn(str(Path.home()),json.dumps(data))
        with patch("ui.main_window.QMessageBox.about") as about:self.window._show_about()
        self.assertIn(VERSION,about.call_args.args[2])
        with patch("ui.main_window.QDialog.exec",return_value=QDialog.Rejected):self.window._show_capabilities()


if __name__=="__main__":unittest.main()
