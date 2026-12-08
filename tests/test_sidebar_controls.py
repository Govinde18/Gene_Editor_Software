"""Synthetic checks for sidebar modes, hybridization and persistent DNA colours."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
import random
import tempfile
from pathlib import Path
from Bio.Seq import Seq
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.hybridization import binding_sites,display_primers
from core.engine import CoreEngine
from core.commands import InsertCommand,DeleteCommand


def random_dna(length):
    rng=random.Random(215);return "".join(rng.choice("ACGT") for _ in range(length))


class HybridizationTests(unittest.TestCase):
    def test_both_strands_tails_and_multiple_sites(self):
        oligo="ACGTCAGATCGTACCTGACG"
        template="GGG"+oligo+"TTTT"+oligo+"AAAA"+reverse_complement(oligo)+"CCC"
        sites=binding_sites(template,"AAAAAA"+oligo,False,12,-50)
        self.assertEqual([(h[0],h[1],h[2],h[3]) for h in sites],[(3,23,1,20),(27,47,1,20),(51,71,-1,20)])
        self.assertTrue(all(h[5]=="3prime" for h in sites))
        self.assertFalse(binding_sites(template,oligo,False,12,100))

    def test_single_isolated_mismatch_and_no_terminal_extension(self):
        primer="ACGTCAGATCGTACCTGACG";changed=list(primer)
        changed[-7]="A" if changed[-7]!="A" else "C"
        template="GGG"+"".join(changed)+"CCC"
        self.assertFalse(binding_sites(template,primer,False,14,-50))
        sites=binding_sites(template,primer,False,14,-50,True)
        site=next(h for h in sites if h[0]==3 and h[2]==1)
        self.assertEqual((site[3],site[5],site[6]),(20,"3prime",1))
        self.assertIsNotNone(site[4])
        changed=list(primer);changed[-1]="A"
        self.assertFalse(binding_sites("GGG"+"".join(changed)+"CCC",primer,False,14,-50,True))

    def test_additional_five_prime_sites_are_not_extendable(self):
        primer="ACGTCAGATCGTACCTGACG"
        template="GGG"+primer[:14]+"AAAAAAA"
        sites=binding_sites(template,primer,False,12,-50,False,True,12)
        self.assertTrue(sites)
        self.assertTrue(all(h[5]=="5prime" for h in sites))
        sequence=Sequence(seq=template,primers=[Primer(sequence=primer)],hybridization=dict(enabled=True,min_match=12,min_tm=-50,show_5prime=True,min_5prime=12))
        self.assertTrue(all("5′ only" in p.name for p in display_primers(sequence)))

    def test_circular_origin_coordinates_and_split_display(self):
        template=random_dna(100);primer=template[-10:]+template[:8]
        sites=binding_sites(template,primer,True,12,-50)
        self.assertIn((90,108,1,18),[h[:4] for h in sites])
        seq=Sequence(seq=template,primers=[Primer(sequence=primer)],hybridization=dict(enabled=True,min_match=12,min_tm=-50))
        parts=display_primers(seq,split=True)
        self.assertEqual([(p.start,p.end) for p in parts],[(90,100),(0,8)])

    def test_resource_limits_are_explicit(self):
        with self.assertRaises(ValueError):binding_sites("A"*6000,"A"*20,False,12,100)
        with self.assertRaises(ValueError):binding_sites("ACGT","ACGT",False,0)


class SidebarUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def viewer(self,dna="ATG"+"AAA"*30+"TAA"):
        from ui.sequence_viewer import SequenceViewer
        core=CoreEngine();core.set_sequence(Sequence(seq=dna,topology="linear"))
        viewer=SequenceViewer(core);viewer.resize(1100,700);viewer.set_sequence(core.sequence)
        core.subscribe("sequence_edited",lambda seq,cmd:viewer.sequence_edited(cmd.position))
        viewer.show();self.app.processEvents();self.addCleanup(viewer.close)
        return viewer,core

    def test_side_arrows_and_all_single_frame_choices(self):
        viewer,core=self.viewer()
        self.assertEqual(set(viewer._sidebar_arrows),{"enzymes","features","primers","translations","colors"})
        for frame in (1,2,3,-1,-2,-3):
            action=next(a for a in viewer._translation_menu.actions() if a.text()==f"Frame {frame:+} Only")
            action.trigger();self.assertEqual(viewer.canvas()._visible_frames,{frame})
            self.assertIs(viewer._translation_mode_group.checkedAction(),action)
        self.assertIn("Translation Options…",[a.text() for a in viewer._translation_menu.actions()])

    def test_orfs_only_translates_and_selects_predicted_codons(self):
        viewer,core=self.viewer();canvas=viewer.canvas()
        next(a for a in viewer._translation_menu.actions() if a.text()=="ORFs Only").trigger()
        self.assertEqual(canvas._visible_frames,set());self.assertTrue(canvas._coding_tracks)
        feature=next(f for f,cells in canvas._coding_tracks if f.strand==1)
        key=("cds",id(feature));canvas._choose_protein(key,1)
        self.assertEqual(canvas.selected_protein(),"K")
        self.assertEqual(canvas.selected_coding_dna(),"AAA")
        self.assertFalse(core.dirty)
        viewer._set_translation_frames((-2,));self.assertFalse(canvas._orf_only)

    def test_stop_to_stop_option_and_summary(self):
        from smart_tools.sequence_tracks import find_orfs_top_coordinates
        from ui.sequence_display_dialogs import ORFSummaryDialog
        dna="AAACCCGGGAAATAA"
        self.assertFalse(any(o.strand==1 for o in find_orfs_top_coordinates(dna,min_length=9)))
        orfs=find_orfs_top_coordinates(dna,min_length=9,require_start=False)
        forward=next(o for o in orfs if o.strand==1 and o.start==0)
        self.assertEqual(forward.protein,str(Seq(dna).translate())[:-1])
        viewer,core=self.viewer(dna);dialog=ORFSummaryDialog(orfs,viewer)
        dialog.copy();self.assertIn(forward.protein,self.app.clipboard().text());dialog.close()

    def test_custom_colour_strands_map_and_undo(self):
        from ui.main_window import MainWindow
        from ui.sequence_display_controls import apply_dna_color,set_color_mode,clear_dna_colors
        from PySide6.QtGui import QColor
        window=MainWindow();self.addCleanup(window.close);tab=window.current_tab()
        tab.core.set_sequence(Sequence(seq="ACGT"*10,topology="linear"));viewer=tab.seq_viewer;canvas=viewer.canvas()
        apply_dna_color(viewer,[(2,8)],"#f02367",1)
        default=QColor("#123456")
        self.assertEqual(canvas._base_color("G",3,1,default).name(),"#f02367")
        self.assertEqual(canvas._base_color("C",3,-1,default).name(),default.name())
        self.assertEqual(tab.map.canvas._color_regions(),tab.core.sequence.dna_colors)
        tab.core.undo();self.assertFalse(tab.core.sequence.dna_colors)
        tab.core.redo();viewer.select_range(4,6);clear_dna_colors(viewer)
        self.assertEqual([(r["start"],r["end"]) for r in tab.core.sequence.dna_colors],[(2,4),(6,8)])
        set_color_mode(viewer,"GC Content")
        self.assertNotEqual(canvas._base_color("G",0,1,default),canvas._base_color("A",0,1,default))
        self.assertFalse(tab.map.canvas._color_regions());tab.core._set_dirty(False)

    def test_hybridization_dialog_apply_undo_and_nonextendable_sites(self):
        from ui.hybridization_dialog import HybridizationDialog
        primer="ACGTCAGATCGTACCTGACG";viewer,core=self.viewer("GGG"+primer[:14]+"AAAAAAA")
        core.sequence.primers=[Primer(sequence=primer)]
        dialog=HybridizationDialog(core,viewer);dialog.tm.setValue(-50);dialog.five.setChecked(True);dialog.five_match.setValue(12)
        dialog.apply();self.assertTrue(core.sequence.hybridization["enabled"])
        self.assertFalse(core.sequence.primers[0].is_bound)
        self.assertTrue(viewer.canvas()._display_primers)
        core.undo();self.assertFalse(core.sequence.hybridization.get("enabled",False))
        dialog.close()

    def test_commercial_nonredundant_and_supplier_filters(self):
        from ui.main_window import MainWindow
        from ui.sequence_display_controls import populate_enzyme_menu
        from restriction.enzyme_db import ENZYME_DB,nonredundant_enzymes
        window=MainWindow();self.addCleanup(window.close);tab=window.current_tab()
        tab.core.set_sequence(Sequence(seq="GAATTCAAGCTTGGATCC"*3))
        panel=tab.restriction_panel;menu=tab.seq_viewer._sidebar_menus["enzymes"]
        populate_enzyme_menu(tab.seq_viewer,menu)
        for name in ("All Commercial","Nonredundant Commercial","New England Biolabs","Thermo Fisher Scientific"):
            next(a for a in menu.actions() if a.text()==name).trigger()
            self.assertEqual(panel.current_set(),name)
            self.assertGreater(panel._table.rowCount(),0)
        retained=nonredundant_enzymes({"SmaI","XmaI"})
        self.assertEqual(retained,{"SmaI","XmaI"})
        keys=[(ENZYME_DB[n]["pattern"],ENZYME_DB[n]["cut_fwd"],ENZYME_DB[n]["cut_rev"],ENZYME_DB[n]["methylation"]) for n in panel._nonredundant]
        self.assertEqual(len(keys),len(set(keys)));tab.core._set_dirty(False)


class DisplayPersistenceTests(unittest.TestCase):
    def test_invalid_display_metadata_is_rejected(self):
        for value in ([dict(start=-1,end=3,color="#aabbcc")],[dict(start=0,end=3,color="invalid")]):
            with self.assertRaises(ValueError):Sequence.from_dict(dict(seq="ACGT",dna_colors=value))
        with self.assertRaises(ValueError):Sequence.from_dict(dict(seq="ACGT",hybridization=dict(min_match=0)))

    def test_colour_coordinates_and_history_survive_undo_and_native_save(self):
        core=CoreEngine();seq=Sequence(seq="ACGT"*5,topology="linear",dna_colors=[dict(start=2,end=8,strand=0,color="#aabbcc")])
        core.set_sequence(seq);before=seq.to_dict()
        core.do(InsertCommand(5,"GG"))
        self.assertEqual([(r["start"],r["end"]) for r in seq.dna_colors],[(2,5),(7,10)])
        self.assertEqual([(r["start"],r["end"]) for r in seq.history_colors],[(5,7)])
        core.do(DeleteCommand(3,8));core.undo();core.undo()
        self.assertEqual(seq.to_dict(),before)
        core.redo();core.sequence.hybridization=dict(enabled=True,min_match=10,min_tm=40,allow_mismatch=True)
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/"colors.gge");core.save(path)
            other=CoreEngine();other.load_file(path)
            self.assertEqual(other.sequence.to_dict(),core.sequence.to_dict())


if __name__=="__main__":unittest.main()
