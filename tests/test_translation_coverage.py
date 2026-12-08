"""Whole-sequence amino-acid display must not stop at annotation boundaries."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from Bio.Seq import Seq
from core.sequence import Sequence
from core.features import Feature
from smart_tools.sequence_tracks import feature_translation_cells,six_frame_cells


class TranslationCoverageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def viewer(self):
        from ui.sequence_viewer import SequenceViewer
        viewer=SequenceViewer();viewer.resize(1100,750)
        viewer.set_sequence(Sequence(seq="ATGAAATAA"*20,features=[
            Feature(name="annotated",type="CDS",start=9,end=18),
            Feature(name="noncoding",type="promoter",start=45,end=54)]))
        viewer.show();self.app.processEvents();self.addCleanup(viewer.close)
        return viewer

    def test_default_translates_before_inside_and_after_cds(self):
        viewer=self.viewer();canvas=viewer.canvas()
        self.assertEqual(canvas._visible_frames,{1})
        cells=list(canvas._translation_geometry(0,len(viewer.sequence)))
        frames=[cell for cell in cells if cell[0]==("frame",1)]
        self.assertEqual([cell[2] for cell in frames],list(str(Seq(viewer.sequence.seq).translate())))
        self.assertEqual(len([cell for cell in cells if cell[0][0]=="cds"]),3)
        self.assertTrue(any(cell[3]==(177,178,179) for cell in frames))
        self.assertFalse(viewer.sequence.features[1].qualifiers)

    def test_every_preset_and_master_toggle(self):
        viewer=self.viewer();canvas=viewer.canvas()
        for title,frames in viewer._translation_presets.items():
            with self.subTest(preset=title):
                action=next(a for a in viewer._translation_menu.actions() if a.text()==title)
                action.trigger()
                self.assertEqual(canvas._visible_frames,set(frames))
                self.assertTrue(canvas._coding_tracks)
        self.assertIn("All 6",viewer._translation_btn.text())
        viewer._act_trans.setChecked(False)
        self.assertEqual(canvas._visible_frames,set());self.assertEqual(canvas._coding_tracks,[])
        viewer._act_trans.setChecked(True)
        self.assertEqual(len(canvas._visible_frames),6)

    def test_disabling_feature_translation_keeps_full_sequence(self):
        viewer=self.viewer();canvas=viewer.canvas()
        viewer._act_feature_trans.setChecked(False)
        self.assertEqual(canvas._coding_tracks,[])
        self.assertEqual(canvas._visible_frames,{1})
        viewer._set_translation_frames(())
        self.assertTrue(canvas._coding_tracks)
        self.assertEqual(canvas._visible_frames,set())

    def test_reverse_laci_like_feature_and_all_frames_are_selectable(self):
        viewer=self.viewer();canvas=viewer.canvas()
        viewer.set_sequence(Sequence(seq="GGGTTATTTCATCCC",features=[
            Feature(name="synthetic lacI-like",type="CDS",start=3,end=12,strand=-1)]))
        self.assertEqual("".join(canvas._coding_tracks[0][1].values()),"MK*")
        viewer._set_translation_frames((1,2,3,-1,-2,-3))
        for frame in (1,2,3,-1,-2,-3):
            cells=list(six_frame_cells(viewer.sequence.seq,0,len(viewer.sequence),frame))
            cells.sort(reverse=frame<0)
            canvas._choose_protein(("frame",frame),1)
            self.assertEqual(canvas.selected_protein(),cells[1][1])
            self.assertEqual(sum(b-a for a,b in canvas.selected_ranges()),3)

    def test_explicit_protein_annotation_and_peptides_are_translated(self):
        features=[Feature(name="recorded",type="gene",start=0,end=9,qualifiers={"translation":"MK"}),
                  Feature(type="mat_peptide",start=9,end=18),
                  Feature(type="cds",start=18,end=27),
                  Feature(type="promoter",start=27,end=36),
                  Feature(type="gene",start=36,end=45)]
        tracks=feature_translation_cells(Sequence(seq="ATGAAATAA"*5,features=features))
        self.assertEqual([feature for feature,cells in tracks],features[:3])
        for feature,cells in tracks:self.assertEqual("".join(cells.values()),"MK*")

    def test_peptide_fragment_does_not_gain_an_initiator_methionine(self):
        feature=Feature(type="mat_peptide",start=0,end=9)
        cells=feature_translation_cells(Sequence(seq="CTGAAATAA",features=[feature]))[0][1]
        self.assertEqual("".join(cells.values()),"LK*")


if __name__=="__main__":unittest.main()
