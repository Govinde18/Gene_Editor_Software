"""Coordinate transforms preserve biological coding order and oligo identities."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from unittest.mock import patch
from PySide6.QtWidgets import QApplication,QDialog
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from core.primers import Primer
from core.sequence_orientation import orient_sequence
from core.engine import CoreEngine


def coding(sequence,feature):
    pieces=feature.parts or [[feature.start,feature.end]]
    text="".join(sequence.seq[a:b] if feature.strand>=0 else sequence.seq[a:b].translate(COMPLEMENT)[::-1] for a,b in pieces)
    return text


class SequenceOrientationTests(unittest.TestCase):
    def source(self):
        sequence=Sequence(name="Synthetic orientation",seq="ATGAAACCCGGGTTTTAAACGTCAGTACCGATG",topology="circular",
            features=[Feature(type="CDS",name="forward",start=0,end=18),
                      Feature(type="CDS",name="reverse joined",start=3,end=27,strand=-1,parts=[[21,27],[3,12]])])
        n=len(sequence)
        sequence.primers=[Primer(name="forward",sequence=sequence.seq[4:16],start=4,end=16),
            Primer(name="origin reverse",sequence=(sequence.seq[-6:]+sequence.seq[:6]).translate(COMPLEMENT)[::-1],start=n-6,end=n+6,strand=-1),
            Primer(name="unbound",sequence="TTTCCCCCCAAA")]
        sequence.dna_colors=[dict(start=2,end=15,strand=1,color="#e04466")]
        sequence.history_colors=[dict(start=1,end=5,strand=0,color="#ff8800")]
        sequence.features[0].qualifiers={"codon_start":"2","transl_table":"2"}
        return sequence

    def test_reverse_complement_preserves_coding_dna_and_is_involution(self):
        from Bio.Seq import Seq
        sequence=self.source();before=sequence.to_dict();result=orient_sequence(sequence,"reverse_complement")
        self.assertEqual(result.seq,str(Seq(sequence.seq).reverse_complement()))
        ambiguous=Sequence(seq="ACGTNRYWSKMBDHV")
        self.assertEqual(orient_sequence(ambiguous,"reverse_complement").seq,str(Seq(ambiguous.seq).reverse_complement()))
        for old,new in zip(sequence.features,result.features):
            self.assertEqual(coding(sequence,old),coding(result,new));self.assertEqual(new.strand,-old.strand)
        for old,new in zip(sequence.primers,result.primers):
            self.assertEqual(old.sequence,new.sequence)
            if old.is_bound:self.assertEqual(new.strand,-old.strand)
        self.assertEqual(orient_sequence(result,"reverse_complement").to_dict(),before)
        self.assertEqual(sequence.to_dict(),before)

    def test_every_origin_preserves_coding_dna_and_primer_binding_segments(self):
        from smart_tools.sequence_tracks import feature_translation_cells
        sequence=self.source();n=len(sequence)
        expected=["".join(cells.values()) for _,cells in feature_translation_cells(sequence)]
        for origin in range(n):
            result=orient_sequence(sequence,"rotate_origin",origin)
            self.assertEqual(result.seq,sequence.seq[origin:]+sequence.seq[:origin])
            for old,new in zip(sequence.features,result.features):self.assertEqual(coding(sequence,old),coding(result,new))
            self.assertEqual(["".join(cells.values()) for _,cells in feature_translation_cells(result)],expected)
            for old,new in zip(sequence.primers,result.primers):
                if not old.is_bound:continue
                def segment(source,primer):return (source.seq+source.seq)[primer.start:primer.end]
                self.assertEqual(segment(sequence,old),segment(result,new))
                self.assertEqual(old.sequence,new.sequence);self.assertEqual(old.strand,new.strand)

    def test_colour_regions_follow_their_original_bases_and_strands(self):
        sequence=self.source();n=len(sequence)
        for operation,origin in (("reverse_complement",0),("rotate_origin",8)):
            result=orient_sequence(sequence,operation,origin)
            for key in ("dna_colors","history_colors"):
                old=getattr(sequence,key)[0]
                expected={(n-1-position if operation=="reverse_complement" else (position-origin)%n) for position in range(old["start"],old["end"])}
                regions=getattr(result,key)
                self.assertEqual({position for region in regions for position in range(region["start"],region["end"])},expected)
                self.assertTrue(all(region["strand"]==(-old["strand"] if operation=="reverse_complement" else old["strand"]) for region in regions))

    def test_engine_undo_redo_restores_exact_annotation_state_and_noop_is_not_history(self):
        core=CoreEngine();core.set_sequence(self.source());before=core.sequence.to_dict()
        self.assertFalse(core.orient_sequence("rotate_origin",0));self.assertFalse(core.can_undo)
        self.assertTrue(core.orient_sequence("rotate_origin",8));after=core.sequence.to_dict()
        core.undo();self.assertEqual(core.sequence.to_dict(),before)
        core.redo();self.assertEqual(core.sequence.to_dict(),after)
        self.assertEqual(core.history[-1].kind,"orientation")

    def test_invalid_operations_and_embedded_position_qualifiers_are_rejected(self):
        sequence=self.source();sequence.topology="linear"
        with self.assertRaises(ValueError):orient_sequence(sequence,"rotate_origin",2)
        with self.assertRaises(ValueError):orient_sequence(Sequence(seq=""),"reverse_complement")
        sequence=self.source();sequence.features[0].qualifiers["transl_except"]="(pos:1..3,aa:Sec)"
        before=sequence.to_dict()
        with self.assertRaisesRegex(ValueError,"transl_except"):orient_sequence(sequence,"reverse_complement")
        self.assertEqual(sequence.to_dict(),before)


class OrientationUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def test_preview_does_not_modify_source_and_apply_is_one_undoable_action(self):
        from ui.main_window import MainWindow
        from ui.sequence_orientation_dialog import SequenceOrientationDialog
        window=MainWindow();self.addCleanup(window.deleteLater)
        source=SequenceOrientationTests().source();window.core.set_sequence(source);before=source.to_dict()
        dialog=SequenceOrientationDialog(source,"rotate_origin",8)
        self.addCleanup(dialog.deleteLater);self.assertEqual(source.to_dict(),before)
        self.assertEqual(dialog.result.seq,source.seq[8:]+source.seq[:8])
        def accept(preview):
            preview.origin.setValue(9);preview.accept();return QDialog.Accepted
        with patch.object(SequenceOrientationDialog,"exec",accept):window._orient_document("rotate_origin")
        self.assertEqual(window.core.sequence.seq,before["seq"][8:]+before["seq"][:8])
        self.assertIsNone(window.current_viewer().get_selected_range())
        window.core.undo();self.assertEqual(window.core.sequence.to_dict(),before)

    def test_cancel_preview_preserves_current_document(self):
        from ui.main_window import MainWindow
        window=MainWindow();self.addCleanup(window.deleteLater)
        source=SequenceOrientationTests().source();window.core.set_sequence(source);before=source.to_dict()
        with patch("ui.sequence_orientation_dialog.SequenceOrientationDialog.exec",return_value=QDialog.Rejected):
            window._orient_document("reverse_complement")
        self.assertEqual(source.to_dict(),before);self.assertFalse(window.core.can_undo)


if __name__=="__main__":unittest.main()
