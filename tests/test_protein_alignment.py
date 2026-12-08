import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from unittest.mock import patch
from smart_tools.protein_alignment import align_proteins


class ProteinAlignmentTests(unittest.TestCase):
    def test_known_matrix_score_and_terminal_stop_handling(self):
        result=align_proteins("WAC*","WAC")
        self.assertEqual(result["score"],24)
        self.assertEqual(result["matches"],3)
        self.assertEqual(result["identity"],100)

    def test_global_conservation_indel_columns_and_identity_denominator(self):
        a="MAEKWYYYFCKL";b="MAEKWYYFCKL"
        result=align_proteins(a,b)
        self.assertEqual(result["aligned_reference"].replace("-",""),a)
        self.assertEqual(result["aligned_query"].replace("-",""),b)
        self.assertEqual(result["gaps"],1)
        self.assertEqual(result["matches"]+result["mismatches"]+result["gaps"]+result["unresolved"],result["columns"])
        self.assertAlmostEqual(result["identity"],100*len(b)/len(a))

    def test_local_coordinates_and_unsupported_or_unresolved_residues(self):
        result=align_proteins("AAAAWWWWGGGG","WWWW",mode="local")
        self.assertEqual((result["reference_start"],result["reference_end"]),(4,8))
        result=align_proteins("MX","MX")
        self.assertEqual(result["matches"],1);self.assertEqual(result["unresolved"],1)
        self.assertEqual(result["identity"],50)
        for text in ("MU","MA*KL","MJ"):
            with self.assertRaises(ValueError):align_proteins(text,"MKK")
        with self.assertRaises(ValueError):align_proteins("WW","PP",mode="local")
        with self.assertRaises(ValueError):align_proteins("M"*5100,"M"*5100)

    def test_worker_serialization(self):
        import json
        from smart_tools.analysis_worker import run
        with TemporaryDirectory() as folder:
            source=Path(folder)/"input.json";output=Path(folder)/"output.json"
            source.write_text(json.dumps({"kind":"protein_pairwise","args":{"reference":"WAC","query":"WAC"}}))
            run(str(source),str(output))
            self.assertEqual(json.loads(output.read_text())["result"]["identity"],100)


class ProteinAlignmentUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_result_selection_export_and_invalidation(self):
        from ui.protein_workspace import ProteinWorkspace
        from core.protein import ProteinDocument,ProteinRecord
        from PySide6.QtWidgets import QMessageBox
        workspace=ProteinWorkspace(ProteinDocument(ProteinRecord(sequence="AAAAWWWWGGGG")))
        def cleanup():
            with patch("ui.protein_workspace.QMessageBox.question",return_value=QMessageBox.Discard):workspace.close()
        self.addCleanup(cleanup)
        panel=workspace.alignment;panel.query.setPlainText("WWWW");panel.mode.setCurrentText("local")
        panel.completed(align_proteins(panel.reference,"WWWW",mode="local"))
        panel.select_region()
        self.assertEqual(workspace.sequence_view.textCursor().selectedText(),"WWWW")
        with TemporaryDirectory() as folder:
            path=Path(folder)/"alignment.fasta"
            with patch("ui.protein_alignment_panel.QFileDialog.getSaveFileName",return_value=(str(path),"Aligned FASTA (*.fasta)")):
                panel.export()
            from Bio import SeqIO
            with path.open() as stream:records=list(SeqIO.parse(stream,"fasta"))
            self.assertEqual(str(records[0].seq),"WWWW")
            self.assertEqual(str(records[1].seq),"WWWW")
        panel.query.setPlainText("AAA")
        self.assertIsNone(panel.result);self.assertFalse(panel.export_button.isEnabled())


if __name__=="__main__":unittest.main()
