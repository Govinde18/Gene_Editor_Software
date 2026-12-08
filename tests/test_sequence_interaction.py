"""Rendered-row clicking and exact feature/codon selection on synthetic DNA."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from Bio.Seq import Seq
from PySide6.QtCore import Qt,QPoint
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature


class SequenceInteractionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def viewer(self,dna,features=(),width=1000):
        from ui.sequence_viewer import SequenceViewer
        viewer=SequenceViewer();viewer.resize(width,750)
        viewer.set_sequence(Sequence(seq=dna,features=list(features),topology="linear"))
        viewer.show();self.app.processEvents()
        self.addCleanup(viewer.close)
        return viewer

    def point(self,canvas,rect,line=0):
        return QPoint(round(rect.center().x()-canvas.horizontalScrollBar().value()),
                      round(rect.center().y()+canvas.line_view_y(line)))

    def protein(self,canvas,kind="cds",index=0,frame=None):
        for line in range(canvas.n_lines):
            a=line*canvas._bases_per_line;b=min(len(canvas.sequence),a+canvas._bases_per_line)
            for cell in canvas._translation_geometry(a,b):
                if cell[0][0]==kind and cell[1]==index and (frame is None or cell[0][1]==frame):return line,cell
        self.fail("Amino-acid cell not rendered")

    def click_protein(self,viewer,index=0,kind="cds",frame=None,modifiers=Qt.NoModifier):
        canvas=viewer.canvas();line,cell=self.protein(canvas,kind,index,frame)
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,modifiers,self.point(canvas,cell[-1],line))
        self.app.processEvents();return cell

    def test_single_feature_click_selects_full_dna_and_compound_segments(self):
        feature=Feature(name="synthetic",start=12,end=45)
        viewer=self.viewer("ACGT"*30,[feature]);canvas=viewer.canvas()
        rendered,rect=next(canvas._feature_geometry(0,canvas._bases_per_line))
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(canvas,rect))
        self.assertEqual(viewer.get_selected_range(),(12,45))
        self.assertEqual(viewer.get_selected_text(),canvas.sequence.seq[12:45])
        compound=Feature(name="joined",start=0,end=40,parts=[[0,9],[30,40]])
        viewer.set_sequence(Sequence(seq="ACGT"*20,features=[compound]));self.app.processEvents()
        _,rect=next(canvas._feature_geometry(0,canvas._bases_per_line))
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(canvas,rect))
        self.assertEqual(viewer.get_selected_ranges(),[(0,9),(30,40)])
        self.assertIsNone(viewer.get_selected_range())
        self.assertEqual(len(viewer.get_selected_text()),19)

    def test_primer_track_click_selects_binding_region_and_double_click_activates(self):
        from core.primers import Primer
        primer=Primer(name="M13 forward",sequence="ACGTACGTACGTACGT",start=8,end=24,strand=1)
        viewer=self.viewer("TTTTTTTTACGTACGTACGTACGT"+"T"*30)
        viewer.set_sequence(Sequence(seq=viewer.canvas().sequence.seq,primers=[primer],topology="linear"))
        self.app.processEvents();canvas=viewer.canvas()
        line,a,b,row=next((0,*entry[1:]) for entry in canvas._primer_rows[(0,1)])
        x=round((canvas._x_for_index(a)+canvas._x_for_index(b-1)+canvas._cw)/2)
        y=canvas.line_geometry(0).top_offset-3-row*canvas._primer_row_step
        point=QPoint(x-canvas.horizontalScrollBar().value(),y)
        activated=[];viewer.primer_activated.connect(activated.append)
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
        self.assertEqual(viewer.get_selected_range(),(8,24))
        self.assertEqual(viewer.get_selected_text(),primer.sequence)
        QTest.mouseDClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
        self.app.processEvents()
        self.assertEqual(activated,[primer])
        circular_dna="ACGT"*10
        crossing=Primer(name="origin primer",sequence=circular_dna[35:]+circular_dna[:7],
                        start=35,end=47,strand=1)
        viewer.set_sequence(Sequence(seq=circular_dna,primers=[crossing],topology="circular"))
        self.app.processEvents();canvas=viewer.canvas()
        _,a,b,row=canvas._primer_rows[(0,1)][0]
        point=QPoint(round((canvas._x_for_index(a)+canvas._x_for_index(b-1)+canvas._cw)/2),
                     canvas.line_geometry(0).top_offset-3-row*canvas._primer_row_step)
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
        self.assertEqual(viewer.get_selected_ranges(),[(0,7),(35,40)])

    def test_primer_edit_replaces_record_as_one_undoable_change(self):
        from unittest.mock import patch
        from PySide6.QtWidgets import QDialog
        from core.engine import CoreEngine
        from core.primers import Primer
        from ui.primer_panel import PrimerPanel
        primer=Primer(name="Old primer",sequence="ACGTACGTACGT",start=4,end=16)
        core=CoreEngine();core.set_sequence(Sequence(seq="TTTTACGTACGTACGT"+"A"*20,primers=[primer]))
        panel=PrimerPanel(core);self.addCleanup(panel.close)
        class AcceptedEdit:
            def __init__(self,*args,**kwargs):pass
            def deleteLater(self):pass
            def exec(self):return QDialog.Accepted
            def values(self):return ("Updated primer",primer.sequence,"edited from sequence view")
        with patch("ui.primer_panel.PrimerEditDialog",AcceptedEdit):
            panel.my_primers._edit_primer(primer)
        self.assertEqual(core.sequence.primers[0].name,"Updated primer")
        self.assertTrue(core.can_undo)
        core.undo()
        self.assertEqual(core.sequence.primers[0].name,"Old primer")

    def test_primer_context_menu_copies_ordered_oligo_and_opens_matching_editor(self):
        from core.primers import Primer,reverse_complement
        primer=Primer(name="reverse primer",sequence="GACTGACTGACT",start=3,end=15,strand=-1)
        from core.engine import CoreEngine
        from ui.sequence_viewer import SequenceViewer
        core=CoreEngine();core.set_sequence(Sequence(seq="A"*40,primers=[primer]))
        viewer=SequenceViewer(core);viewer.resize(1000,750);viewer.set_sequence(core.sequence);viewer.show();self.addCleanup(viewer.close)
        self.app.processEvents();canvas=viewer.canvas()
        point=QPoint(canvas._x_for_index(5),canvas.line_geometry(0).primer_bottom_y+4)
        menu=canvas._context_menu(point);self.addCleanup(menu.close)
        actions={action.text():action for action in menu.actions()}
        actions["Copy Primer (5′→3′)"].trigger()
        self.assertEqual(self.app.clipboard().text(),primer.sequence)
        actions["Copy Primer Reverse Complement"].trigger()
        self.assertEqual(self.app.clipboard().text(),reverse_complement(primer.sequence))
        activated=[];viewer.primer_activated.connect(activated.append)
        actions["Edit Primer…"].trigger()
        self.assertEqual(activated,[primer])

    def test_primer_editor_rejects_invalid_bases_and_updates_statistics(self):
        from ui.primer_panel import PrimerEditDialog
        dialog=PrimerEditDialog();self.addCleanup(dialog.close)
        dialog._seq.setText("acgt acgt acgt")
        self.assertTrue(dialog._ok.isEnabled())
        self.assertIn("12 nt",dialog._stats.text())
        self.assertEqual(dialog.values()[1],"ACGTACGTACGT")
        dialog._seq.setText("ACGT!ACGT")
        self.assertFalse(dialog._ok.isEnabled())
        dialog.accept()
        self.assertEqual(dialog.result(),0)
        dialog._seq.setText("ACGTNNNNACGT")
        self.assertTrue(dialog._ok.isEnabled())
        self.assertIn("unavailable",dialog._stats.text())

    def test_overlapping_feature_rows_remain_individually_clickable(self):
        features=[Feature(name=f"feature {i}",start=i,end=40+i) for i in range(9)]
        viewer=self.viewer("ACGT"*20,features);canvas=viewer.canvas()
        self.assertGreaterEqual(canvas._feature_rows,9)
        for feature,rect in canvas._feature_geometry(0,canvas._bases_per_line):
            QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(canvas,rect))
            self.assertEqual(viewer.get_selected_range(),(feature.start,feature.end))

    def test_single_residue_copy_and_codon_start(self):
        viewer=self.viewer("AATGAAATAA",[Feature(type="CDS",start=0,end=10,qualifiers={"codon_start":"2"})])
        self.click_protein(viewer)
        canvas=viewer.canvas()
        self.assertEqual(viewer.get_selected_ranges(),[(1,4)])
        self.assertEqual(canvas.selected_protein(),"M")
        self.assertEqual(canvas.selected_coding_dna(),"ATG")
        QTest.keyClick(canvas,Qt.Key_C,Qt.ControlModifier)
        self.assertEqual(self.app.clipboard().text(),"M")
        self.assertIn("1 aa",viewer._sel_label.text())
        self.assertLess(canvas._extra_y,canvas._feature_y)

    def test_unannotated_dna_has_a_selectable_default_translation(self):
        viewer=self.viewer("ATGAAATAA")
        self.assertEqual(viewer.canvas()._visible_frames,{1})
        self.click_protein(viewer,1,"frame",1)
        self.assertEqual(viewer.canvas().selected_protein(),"K")
        self.assertEqual(viewer.get_selected_range(),(3,6))
        viewer._act_auto_frame.setChecked(False)
        self.assertEqual(viewer.canvas()._visible_frames,set())
        self.assertEqual(viewer.canvas().selected_protein(),"")

    def test_reverse_residue_and_visual_arrow_navigation(self):
        viewer=self.viewer("TTATTTCAT",[Feature(type="CDS",start=0,end=9,strand=-1)])
        self.click_protein(viewer)
        canvas=viewer.canvas()
        self.assertEqual(viewer.get_selected_ranges(),[(6,9)])
        self.assertEqual(viewer.get_selected_text(),"CAT")
        self.assertEqual(canvas.selected_coding_dna(),"ATG")
        QTest.keyClick(canvas,Qt.Key_Left)
        self.assertEqual(canvas.selected_protein(),"K")
        self.assertEqual(viewer.get_selected_ranges(),[(3,6)])
        QTest.keyClick(canvas,Qt.Key_Left,Qt.ShiftModifier)
        self.assertEqual(canvas.selected_protein(),"K*")
        self.assertEqual(viewer.get_selected_ranges(),[(0,6)])

    def test_entire_translation_keeps_reverse_and_spliced_coding_order(self):
        viewer=self.viewer("TTATT"+"CCCCC"+"CCAT",[Feature(type="CDS",start=0,end=14,
            strand=-1,parts=[[10,14],[0,5]])])
        self.click_protein(viewer)
        viewer.canvas().select_translation()
        self.assertEqual(viewer.canvas().selected_protein(),"ME*")
        self.assertEqual(viewer.canvas().selected_coding_dna(),"ATGGAATAA")
        self.assertEqual(viewer.get_selected_ranges(),[(0,5),(10,14)])

    def test_all_six_frames_select_their_correct_oriented_triplet(self):
        dna="ACGATGAAATAGGTCAGTACCGATTTACCCGTA"
        viewer=self.viewer(dna)
        for frame in (1,2,3,-1,-2,-3):
            with self.subTest(frame=frame):
                for action in viewer._frame_actions.values():action.setChecked(False)
                viewer._frame_actions[frame].setChecked(True);self.app.processEvents()
                self.click_protein(viewer,1,"frame",frame)
                coding=dna if frame>0 else str(Seq(dna).reverse_complement())
                triplet=coding[abs(frame)-1+3:abs(frame)-1+6]
                self.assertEqual(viewer.canvas().selected_coding_dna(),triplet)
                self.assertEqual(viewer.canvas().selected_protein(),str(Seq(triplet).translate()))
                self.assertEqual(sum(b-a for a,b in viewer.get_selected_ranges()),3)

    def test_spliced_codons_select_three_bases_without_selecting_intron(self):
        forward="AATGA"+"CCCCC"+"AATAA"
        for reverse in (False,True):
            with self.subTest(reverse=reverse):
                dna=str(Seq(forward).reverse_complement()) if reverse else forward
                parts=[[10,15],[0,5]] if reverse else [[0,5],[10,15]]
                viewer=self.viewer(dna,[Feature(type="CDS",start=0,end=15,parts=parts,
                    strand=-1 if reverse else 1,qualifiers={"codon_start":"2"})])
                self.click_protein(viewer,1)
                self.assertEqual(viewer.canvas().selected_protein(),"K")
                self.assertEqual(viewer.canvas().selected_coding_dna(),"AAA")
                self.assertEqual(viewer.get_selected_ranges(),[(3,5),(10,11)] if reverse else [(4,5),(10,12)])
                self.assertEqual(sum(b-a for a,b in viewer.get_selected_ranges()),3)
                self.assertIsNone(viewer.get_selected_range())

    def test_circular_origin_codon_and_feature_selection(self):
        dna="TGAAATAA"+"CCCC"+"A"
        feature=Feature(type="CDS",name="origin CDS",start=0,end=13,parts=[[12,13],[0,8]])
        viewer=self.viewer(dna,[feature])
        viewer.select_feature(feature)
        self.assertEqual(viewer.get_selected_ranges(),[(12,13),(0,8)])
        self.assertEqual(viewer.get_selected_text(),"ATGAAATAA")
        self.click_protein(viewer,0)
        self.assertEqual(viewer.get_selected_ranges(),[(0,2),(12,13)])
        self.assertEqual(viewer.canvas().selected_coding_dna(),"ATG")
        self.assertEqual(viewer.canvas().selected_protein(),"M")

    def test_codon_crossing_line_boundary_and_nucleotide_double_click(self):
        dna="CCCCCCCCATGAAATAACCC"
        viewer=self.viewer(dna,[Feature(type="CDS",start=8,end=17)]);canvas=viewer.canvas()
        canvas.set_line_width(10);self.app.processEvents()
        self.click_protein(viewer,0)
        self.assertEqual(viewer.get_selected_ranges(),[(8,11)])
        point=QPoint(canvas._x_for_index(9)+2,canvas.line_geometry(0).top_offset+3)
        QTest.mouseDClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
        self.assertEqual(viewer.get_selected_ranges(),[(8,11)])
        self.assertEqual(canvas.selected_protein(),"")

    def test_drag_shift_click_three_letter_display_and_edit_guard(self):
        from core.engine import CoreEngine
        from ui.sequence_viewer import SequenceViewer
        core=CoreEngine();core.set_sequence(Sequence(seq="ATGAAAGGGTAA",features=[Feature(type="CDS",start=0,end=12)]))
        viewer=SequenceViewer(core);viewer.resize(1000,650);viewer.set_sequence(core.sequence)
        viewer.show();self.app.processEvents();self.addCleanup(viewer.close)
        canvas=viewer.canvas()
        _,first=self.protein(canvas,index=0);_,third=self.protein(canvas,index=2)
        QTest.mousePress(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(canvas,first[-1]))
        QTest.mouseMove(canvas.viewport(),self.point(canvas,third[-1]))
        QTest.mouseRelease(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(canvas,third[-1]))
        self.assertEqual(canvas.selected_protein(),"MKG")
        self.click_protein(viewer,1,modifiers=Qt.ShiftModifier)
        self.assertEqual(canvas.selected_protein(),"MK")
        viewer._act_three.setChecked(True);self.app.processEvents()
        self.click_protein(viewer,2)
        self.assertEqual(canvas.selected_protein(),"G")
        canvas.set_edit_mode(True)
        QTest.keyClick(canvas,Qt.Key_Delete);QTest.keyClicks(canvas,"A")
        self.app.clipboard().setText("ACG");canvas.paste()
        self.assertEqual(core.seq_str,"ATGAAAGGGTAA")
        self.assertFalse(core.can_undo)

    def test_feature_click_keeps_sequence_view_and_links_feature_list_and_map(self):
        from ui.main_window import MainWindow,NAV_SEQ
        window=MainWindow();window.show();tab=window.current_tab()
        feature=Feature(name="clickable",start=6,end=24)
        tab.core.set_sequence(Sequence(seq="ACGT"*20,features=[feature]))
        tab.set_nav(NAV_SEQ);self.app.processEvents()
        canvas=tab.seq_viewer.canvas();_,rect=next(canvas._feature_geometry(0,canvas._bases_per_line))
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(canvas,rect))
        self.assertEqual(tab.nav_index(),NAV_SEQ)
        self.assertEqual(tab.map.canvas._selection,(6,24))
        self.assertIs(tab.map.canvas._selected_feature,feature)
        self.assertEqual(tab.feature_panel._table.currentRow(),0)
        tab.core._set_dirty(False);window.close()


if __name__=="__main__":unittest.main()
