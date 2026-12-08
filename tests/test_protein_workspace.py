"""Protein document safety, translation correctness, and independent workspace UI."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import unittest
from Bio.Seq import Seq
from Bio import SeqIO
from core.protein import (ProteinRecord,ProteinDocument,read_protein,save_protein,
    export_protein_fasta,protein_properties,translate_dna)


class ProteinCoreTests(unittest.TestCase):
    def test_validation_native_roundtrip_and_unknown_symbols(self):
        record=ProteinRecord(name=" multi\nword ",sequence="mae gkBXZJUO*",notes="Notes",origin="Synthetic source")
        self.assertEqual(record.name,"multi word")
        self.assertEqual(record.sequence,"MAEGKBXZJUO*")
        with self.assertRaises(ValueError):ProteinRecord(sequence="ACGT!")
        with self.assertRaises(ValueError):ProteinRecord(sequence=">protein\nMKK")
        with TemporaryDirectory() as folder:
            path=Path(folder)/"protein.ggp";save_protein(record,path)
            self.assertEqual(read_protein(path),record)
            path.write_text('{"format":"govinde-protein","version":2}')
            with self.assertRaises(ValueError):read_protein(path)

    def test_atomic_failure_preserves_previous_save_and_dirty_state(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/"protein.ggp"
            doc=ProteinDocument(ProteinRecord(sequence="MKK"));doc.save(path)
            original=path.read_bytes();doc.update(replace(doc.record,sequence="MAA"))
            with patch("core.protein.os.replace",side_effect=OSError("locked")):
                with self.assertRaises(OSError):doc.save(path)
            self.assertEqual(path.read_bytes(),original);self.assertTrue(doc.dirty)
            self.assertEqual(len(list(Path(folder).iterdir())),1)

    def test_undo_redo_saved_checkpoint_and_redo_branch(self):
        first=ProteinRecord(sequence="MKK");doc=ProteinDocument(first)
        second=replace(first,sequence="MAA");doc.update(second)
        with TemporaryDirectory() as folder:
            doc.save(Path(folder)/"protein.ggp");self.assertFalse(doc.dirty)
            doc.undo();self.assertTrue(doc.dirty);self.assertEqual(doc.record,first)
            doc.redo();self.assertFalse(doc.dirty)
            doc.undo();doc.update(replace(first,name="Changed"));self.assertFalse(doc.can_redo)

    def test_fasta_export_read_and_multi_record_rejection(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/"protein.faa"
            record=ProteinRecord(name="two words",sequence="MKK*",description="synthetic protein",notes="native only")
            export_protein_fasta(record,path)
            parsed=SeqIO.read(path,"fasta")
            self.assertEqual(str(parsed.seq),"MKK*")
            self.assertEqual(parsed.id,"two_words")
            self.assertEqual(read_protein(path).description,"synthetic protein")
            path.write_text(">one\nMKK\n>two\nMAA\n")
            with self.assertRaisesRegex(ValueError,"exactly one"):read_protein(path)

    def test_properties_terminal_stop_ambiguity_and_reference_mass(self):
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
        peptide="MAEGHKKWYYFCL"
        values,counts,note=protein_properties(ProteinRecord(sequence=peptide+"*"))
        self.assertAlmostEqual(values["Average molecular weight (Da)"],ProteinAnalysis(peptide).molecular_weight())
        self.assertAlmostEqual(values["Theoretical pI"],ProteinAnalysis(peptide).isoelectric_point())
        self.assertEqual(values["Residues"],len(peptide));self.assertEqual(counts["*"],1)
        for unsupported in ("MAAX","MK*AA","*"):
            values,_,note=protein_properties(ProteinRecord(sequence=unsupported))
            self.assertNotIn("Average molecular weight (Da)",values)
            self.assertIn("require",note)

    def test_six_frame_translation_and_alternative_genetic_code(self):
        dna="ATGTGACCGAAATTATAGCCC"
        for code in (1,2):
            for frame in (1,2,3,-1,-2,-3):
                oriented=dna if frame>0 else str(Seq(dna).reverse_complement())
                oriented=oriented[abs(frame)-1:];complete=len(oriented)//3*3
                peptide,remainder=translate_dna(dna,frame,code)
                self.assertEqual(peptide,str(Seq(oriented[:complete]).translate(table=code)))
                self.assertEqual(remainder,len(oriented)-complete)
        self.assertEqual(translate_dna("ATGNNNTAA")[0],"MX*")
        with self.assertRaises(ValueError):translate_dna("AT",1)


class ProteinUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def workspace(self,record):
        from ui.protein_workspace import ProteinWorkspace
        workspace=ProteinWorkspace(ProteinDocument(record))
        def cleanup():
            from PySide6.QtWidgets import QMessageBox
            with patch("ui.protein_workspace.QMessageBox.question",return_value=QMessageBox.Discard):workspace.close()
        self.addCleanup(cleanup)
        return workspace

    def test_edit_validation_and_search_navigation_select_exact_residues(self):
        from ui.protein_workspace import ProteinEditDialog
        dialog=ProteinEditDialog();self.addCleanup(dialog.deleteLater)
        dialog.sequence.setPlainText("MK!AA");self.assertFalse(dialog.ok.isEnabled())
        dialog.sequence.setPlainText("mkaa");dialog.accept();self.assertEqual(dialog.record.sequence,"MKAA")
        workspace=self.workspace(ProteinRecord(sequence="MKAAMKAA"))
        workspace.find.setText("MK");workspace.find_next()
        self.assertEqual(workspace.sequence_view.textCursor().selectedText(),"MK")
        self.assertEqual(workspace.sequence_view.textCursor().selectionStart(),0)
        workspace.find_next();self.assertEqual(workspace.sequence_view.textCursor().selectionStart(),4)
        workspace.navigate_find(-1);self.assertEqual(workspace.sequence_view.textCursor().selectionStart(),0)
        workspace.goto.setValue(7);self.assertEqual(workspace.sequence_view.textCursor().position(),6)

    def test_close_cancel_and_native_save(self):
        from PySide6.QtWidgets import QMessageBox
        workspace=self.workspace(ProteinRecord(sequence="MKK"))
        workspace.show()
        with patch("ui.protein_workspace.QMessageBox.question",return_value=QMessageBox.Cancel):
            self.assertFalse(workspace.close())
        with TemporaryDirectory() as folder:
            path=Path(folder)/"protein.ggp"
            self.assertTrue(workspace._save_to(path));self.assertFalse(workspace.document.dirty)
            self.assertEqual(read_protein(path).sequence,"MKK")

    def test_make_protein_from_reverse_spliced_cds_preserves_source_dna(self):
        from PySide6.QtWidgets import QDialog,QMessageBox
        from core.sequence import Sequence
        from core.features import Feature
        from ui.main_window import MainWindow
        from ui.protein_workspace import ProteinEditDialog
        window=MainWindow();self.addCleanup(window.deleteLater)
        feature=Feature(type="CDS",name="spliced",start=0,end=14,strand=-1,parts=[[10,14],[0,5]])
        sequence=Sequence(seq="TTATTCCCCCCCAT",features=[feature])
        window.core.set_sequence(sequence);snapshot=sequence.to_dict()
        window.current_viewer().select_feature(feature)
        def accept(dialog):
            dialog.accept();return QDialog.Accepted
        with patch.object(ProteinEditDialog,"exec",accept):window._make_protein()
        self.assertEqual(len(window._protein_windows),1)
        workspace=window._protein_windows[0]
        self.assertEqual(workspace.document.record.sequence,"ME*")
        self.assertEqual(sequence.to_dict(),snapshot)
        window._fill_window_menu()
        self.assertTrue(any("Protein" in action.text() for action in window._window_menu.actions()))
        with patch("ui.protein_workspace.QMessageBox.question",return_value=QMessageBox.Discard):workspace.close()

    def test_open_faa_never_creates_dna_document(self):
        from ui.main_window import MainWindow
        window=MainWindow();self.addCleanup(window.deleteLater)
        count=window._tabs.count()
        with TemporaryDirectory() as folder:
            path=Path(folder)/"protein.faa";path.write_text(">synthetic\nMKKW\n")
            window.open_path(str(path));window.open_path(str(path))
            self.assertEqual(len(window._protein_windows),1)
            self.assertEqual(window._tabs.count(),count)
            self.assertIsNone(window.core.sequence)
            window._protein_windows[0].close()


if __name__=="__main__":unittest.main()
