"""Alternative-code translations against Biopython and NCBI-defined examples."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from Bio.Seq import Seq
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from smart_tools.genetic_code import genetic_code,available_genetic_codes
from smart_tools.sequence_tracks import six_frame_cells,feature_translation_cells,find_orfs_top_coordinates


class GeneticCodeTests(unittest.TestCase):
    def test_six_frames_for_every_supported_code(self):
        import itertools
        dna="".join("".join(codon) for codon in itertools.product("ACGT",repeat=3))
        for code,_ in available_genetic_codes():
            for frame in (1,2,3,-1,-2,-3):
                with self.subTest(code=code,frame=frame):
                    oriented=dna if frame>0 else dna.translate(COMPLEMENT)[::-1]
                    coding=oriented[abs(frame)-1:];coding=coding[:len(coding)//3*3]
                    cells=list(six_frame_cells(dna,0,len(dna),frame,code));cells.sort(reverse=frame<0)
                    self.assertEqual("".join(aa for pos,aa in cells),str(Seq(coding).translate(table=code)))

    def test_mitochondrial_stop_changes_and_cds_qualifier(self):
        self.assertEqual(list(six_frame_cells("ATATGAAGA",0,9,1,2)),[(1,"M"),(4,"W"),(7,"*")])
        feature=Feature(name="mito",type="CDS",start=0,end=9,qualifiers={"transl_table":["2"]})
        cells=feature_translation_cells(Sequence(seq="ATATGAAGA",features=[feature]))[0][1]
        self.assertEqual("".join(cells.values()),"MW*")
        orfs=find_orfs_top_coordinates("ATGTGAAGA",min_length=9,table_id=2)
        self.assertTrue(any(o.start==0 and o.end==9 and o.protein=="MW" for o in orfs))

    def test_alternative_start_becomes_initiator_methionine(self):
        dna="GTGAAATAA"
        self.assertFalse(any(o.start==0 and o.strand==1 for o in find_orfs_top_coordinates(dna,min_length=9,table_id=11)))
        orfs=find_orfs_top_coordinates(dna,min_length=9,table_id=11,alternative_starts=True)
        self.assertTrue(any(o.start==0 and o.protein==str(Seq(dna).translate(table=11,cds=True)) for o in orfs))

    def test_context_dependent_and_programmed_exceptions_are_flagged(self):
        for code in (27,28,31,999):
            with self.assertRaises(ValueError):genetic_code(code)
        for qualifiers in ({"transl_table":"28"},{"transl_except":"(pos:3..5,aa:Sec)"},{"exception":"ribosomal slippage"}):
            warnings=[]
            result=feature_translation_cells(Sequence(seq="ATGAAATAA",features=[Feature(type="CDS",start=0,end=9,qualifiers=qualifiers)]),warnings=warnings)
            self.assertEqual(result,[]);self.assertTrue(warnings)


class GeneticCodeUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_display_code_actions_and_unknown_cds_warning(self):
        from ui.sequence_viewer import SequenceViewer
        viewer=SequenceViewer();viewer.set_sequence(Sequence(seq="ATGTGAAGA"))
        viewer._code_actions[2].trigger();self.assertEqual(viewer.canvas()._genetic_code,2)
        viewer._act_orfs.setChecked(True);viewer.canvas()._orf_min_length=9;viewer.canvas()._rebuild_tracks()
        self.assertTrue(any(o.protein=="MW" for o in viewer.canvas()._orfs))
        viewer.set_sequence(Sequence(seq="ATGAAATAA",features=[Feature(type="CDS",start=0,end=9,qualifiers={"transl_table":"999"})]))
        self.assertIn("unavailable",viewer._info_label.text())
        viewer.close()

    def test_orf_tool_saves_code_qualifier_and_clears_stale_results(self):
        from core.engine import CoreEngine
        from ui.smart_tools_panel import ORFTab
        core=CoreEngine();core.new_sequence("synthetic","GTG"+"AAA"*12+"TAA","linear")
        panel=ORFTab(core);panel._min_len.setValue(30)
        panel._code.setCurrentIndex(panel._code.findData(11));panel._atg_only.setChecked(False);panel._find()
        orf=next(o for o in panel._orfs if o[0]==0 and o[2]==1)
        feature=panel._orf_feature(orf)
        self.assertEqual(feature.qualifiers["transl_table"],"11")
        panel._code.setCurrentIndex(0);self.assertEqual(panel._orfs,[])
        panel.close()


if __name__=="__main__":unittest.main()
