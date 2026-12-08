"""Search navigation selects real DNA/codons and exports the chosen peptide."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.sequence_viewer import SequenceViewer


class SearchWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QApplication.instance() or QApplication([])

    def viewer(self,sequence):
        viewer=SequenceViewer();viewer.set_sequence(sequence)
        self.addCleanup(viewer.close)
        return viewer

    def test_first_hit_at_zero_and_previous_next_wrap(self):
        viewer=self.viewer(Sequence(seq="ATGAAAATGAAA",topology="linear"))
        viewer._find.setText("ATG");viewer._on_find_next()
        self.assertEqual(viewer.get_selected_range(),(0,3))
        viewer._on_find_next();self.assertEqual(viewer.get_selected_range(),(6,9))
        viewer._on_find_next();self.assertEqual(viewer.get_selected_range(),(0,3))
        viewer._navigate_find(-1);self.assertEqual(viewer.get_selected_range(),(6,9))

    def test_circular_dna_match_selects_both_origin_segments(self):
        viewer=self.viewer(Sequence(seq="TGAAAAAA",topology="circular"))
        viewer._find.setText("ATG");viewer._on_find_next()
        self.assertEqual(viewer.get_selected_ranges(),[(7,8),(0,2)])
        self.assertEqual(viewer.get_selected_text(),"ATG")

    def test_reverse_spliced_protein_search_and_fasta_export(self):
        feature=Feature(type="CDS",start=0,end=14,strand=-1,parts=[[10,14],[0,5]])
        viewer=self.viewer(Sequence(name="synthetic",seq="TTATTCCCCCCCAT",features=[feature]))
        viewer._set_translation_frames(())
        viewer._search_mode.setCurrentText("Protein");viewer._find.setText("ME")
        viewer._on_find_next()
        self.assertEqual(viewer.canvas().selected_protein(),"ME")
        self.assertEqual(viewer.canvas().selected_coding_dna(),"ATGGAA")
        self.assertEqual(sum(b-a for a,b in viewer.get_selected_ranges()),6)
        with TemporaryDirectory() as folder:
            path=str(Path(folder)/"peptide.faa")
            with patch("ui.sequence_viewer.QFileDialog.getSaveFileName",return_value=(path,"FASTA")):
                viewer.canvas()._export_selected_protein()
            from Bio import SeqIO
            record=SeqIO.read(path,"fasta")
            self.assertEqual(str(record.seq),"ME")

    def test_named_features_primers_and_no_stale_hits_after_document_change(self):
        primer=Primer(name="verification reverse",sequence="ACGTACGT",start=8,end=16,strand=-1)
        feature=Feature(name="Reporter CDS",start=3,end=12)
        viewer=self.viewer(Sequence(seq="ACGT"*10,features=[feature],primers=[primer]))
        viewer._search_mode.setCurrentText("Features");viewer._find.setText("reporter")
        viewer._on_find_next();self.assertEqual(viewer.get_selected_range(),(3,12))
        viewer._search_mode.setCurrentText("Primers");viewer._find.setText("verification")
        viewer._on_find_next();self.assertEqual(viewer.get_selected_range(),(8,16))
        viewer.set_sequence(Sequence(seq="AAAA"))
        self.assertEqual(viewer._search_results,[])

    def test_all_six_frame_search_selects_reverse_codons(self):
        viewer=self.viewer(Sequence(seq="TTATTTCAT"))
        viewer._set_translation_frames((-1,))
        viewer._search_mode.setCurrentText("Protein");viewer._find.setText("MK")
        viewer._on_find_next()
        self.assertEqual(viewer.canvas().selected_protein(),"MK")
        self.assertEqual(viewer.canvas().selected_coding_dna(),"ATGAAA")

    def test_enzyme_name_search_selects_recognition_site_and_refreshes_set(self):
        from restriction.digest import CutSite
        viewer=self.viewer(Sequence(seq="AAAGAATTCAAA"))
        viewer.set_enzyme_sites([CutSite("EcoRI",3,4,8,1,"GAATTC")])
        viewer._search_mode.setCurrentText("Enzymes");viewer._find.setText("ecori")
        viewer._on_find_next()
        self.assertEqual(viewer.get_selected_text(),"GAATTC")
        viewer.set_enzyme_sites([])
        self.assertEqual(viewer._search_results,[])


if __name__=="__main__":unittest.main()
