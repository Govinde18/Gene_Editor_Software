"""Standard-code display and familiar layout regression checks (synthetic DNA)."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from Bio.Seq import Seq
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from smart_tools.sequence_tracks import six_frame_cells,feature_translation_cells,find_orfs_top_coordinates

class TrackTests(unittest.TestCase):
    def test_six_reading_frames_match_biopython(self):
        dna="ACGATGAAATAGGTCAGTACCGATTTACCCGTA"
        for frame in (1,2,3,-1,-2,-3):
            with self.subTest(frame=frame):
                text=dna if frame>0 else dna.translate(COMPLEMENT)[::-1]
                offset=abs(frame)-1
                coding=text[offset:];coding=coding[:len(coding)//3*3]
                expected=str(Seq(coding).translate())
                cells=list(six_frame_cells(dna,0,len(dna),frame))
                cells.sort(reverse=frame<0)
                self.assertEqual("".join(amino for _,amino in cells),expected)

    def test_cds_translation_coordinates_and_codon_start(self):
        forward=Sequence(seq="ATGAAATAA",features=[Feature(type="CDS",start=0,end=9)])
        self.assertEqual(feature_translation_cells(forward)[0][1],{1:"M",4:"K",7:"*"})
        reverse=Sequence(seq="TTATTTCAT",features=[Feature(type="CDS",start=0,end=9,strand=-1)])
        self.assertEqual(feature_translation_cells(reverse)[0][1],{7:"M",4:"K",1:"*"})
        shifted=Sequence(seq="AATGAAATAA",features=[Feature(type="CDS",start=0,end=10,qualifiers={"codon_start":"2"})])
        self.assertEqual(feature_translation_cells(shifted)[0][1],{2:"M",5:"K",8:"*"})

    def test_orf_top_strand_coordinates_and_origin_wrap(self):
        dna="CCCCCCATGAAATAAGGG"
        self.assertIn((6,15,1,"MK"),[(o.start,o.end,o.strand,o.protein) for o in find_orfs_top_coordinates(dna,min_length=9)])
        reverse="GGGTTATTTCATCCCCCC"
        self.assertIn((3,12,-1,"MK"),[(o.start,o.end,o.strand,o.protein) for o in find_orfs_top_coordinates(reverse,min_length=9)])
        circular="AAATAACCCCCCATG"
        self.assertIn((12,21,1,"MK"),[(o.start,o.end,o.strand,o.protein) for o in find_orfs_top_coordinates(circular,True,9)])
        self.assertNotIn((12,21,1),[(o.start,o.end,o.strand) for o in find_orfs_top_coordinates(circular,False,9)])

class FamiliarLayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_menu_order_navigation_and_document_toolbar(self):
        from ui.main_window import MainWindow,NAV_MAP,NAV_SEQ,NAV_ENZ,NAV_FEAT,NAV_PRIM,NAV_HIST
        window=MainWindow();window.show()
        expected=["File","Edit","View","Enzymes","Features","Primers","Actions","Tools","Window","Help"]
        self.assertEqual([action.text().replace("&","") for action in window.menuBar().actions()],expected)
        first=window.current_tab();first.core.new_sequence("synthetic","ATGAAATAA"*20,"linear")
        self.app.processEvents()
        visible=[button.text() for button in first._nav_buttons if not button.isHidden()]
        self.assertEqual(visible,["Map","Sequence","Enzymes","Features","Primers","History"])
        self.assertLess(first.layout().indexOf(first._nav),first.layout().indexOf(first._main_split))
        self.assertIs(window._toolbar.parentWidget(),first)
        from PySide6.QtTest import QTest
        from PySide6.QtCore import Qt
        window.activateWindow();window.setFocus();self.app.processEvents()
        QTest.keyClick(window,Qt.Key_2,Qt.AltModifier);self.app.processEvents()
        self.assertEqual(first.nav_index(),NAV_SEQ)
        second=window.new_tab();self.app.processEvents()
        self.assertIs(window._toolbar.parentWidget(),second)
        window._cycle_document(-1);self.app.processEvents()
        self.assertIs(window._toolbar.parentWidget(),first)
        first.set_nav(NAV_FEAT)
        self.assertTrue(first._left_split.isHidden())
        self.assertFalse(first._panels.isHidden())
        for index in range(window._tabs.count()):window._tabs.widget(index).core._set_dirty(False)
        window.close()

    def test_display_controls_change_tracks_and_minimap(self):
        from ui.sequence_viewer import SequenceViewer
        from PySide6.QtTest import QTest
        from PySide6.QtCore import Qt,QPoint
        viewer=SequenceViewer();viewer.resize(1100,650)
        viewer.set_sequence(Sequence(seq="ATG"+"AAA"*30+"TAA",features=[Feature(name="syntheticCDS",type="CDS",start=0,end=96)]))
        viewer.show();self.app.processEvents()
        viewer._frame_actions[1].setChecked(True)
        viewer._act_orfs.setChecked(True)
        viewer._act_colors.setChecked(True)
        viewer._act_three.setChecked(True)
        viewer._act_align.setChecked(True)
        self.app.processEvents()
        canvas=viewer.canvas()
        self.assertEqual(canvas._translation_frames,{1})
        self.assertTrue(canvas._orfs)
        self.assertTrue(canvas._show_base_colors)
        self.assertTrue(canvas._three_letter)
        self.assertFalse(viewer._alignment_controls.isHidden())
        self.assertFalse(canvas.viewport().grab().isNull())
        viewer._act_minimap.setChecked(False)
        self.assertTrue(viewer._minimap.isHidden())
        viewer._act_minimap.setChecked(True)
        QTest.mouseClick(viewer._minimap,Qt.LeftButton,Qt.NoModifier,QPoint(viewer._minimap.width()//2,12))
        self.assertAlmostEqual(viewer.caret(),len(viewer.sequence)//2,delta=1)
        canvas.set_line_width(70);self.assertEqual(canvas._bases_per_line,70)
        viewer._act_trans.setChecked(False)
        self.assertEqual(canvas._translation_frames,set())
        self.assertEqual(canvas._coding_rows,0)
        self.assertFalse(canvas._show_orfs)
        viewer.close()

    def test_all_nonoverlapping_cds_tracks_share_a_lane(self):
        from ui.sequence_viewer import SequenceViewer
        viewer=SequenceViewer()
        viewer.set_sequence(Sequence(seq="ATGAAATAA"*6,features=[Feature(type="CDS",start=index*9,end=index*9+9) for index in range(6)]))
        self.assertEqual(len(viewer.canvas()._coding_tracks),6)
        self.assertEqual(viewer.canvas()._coding_rows,1)
        viewer.close()

    def test_map_wheel_zoom_uses_short_eased_animation(self):
        from ui.map_widget import MapCanvas
        from PySide6.QtTest import QTest
        canvas=MapCanvas();canvas.resize(700,600)
        canvas.zoom(1.12);canvas.zoom(1.12)
        self.assertAlmostEqual(canvas._zoom_target,1.12**2)
        self.assertEqual(canvas._zoom_animation.duration(),140)
        QTest.qWait(190)
        self.assertAlmostEqual(canvas._zoom,canvas._zoom_target,places=2)
        canvas.zoom(20)
        self.assertEqual(canvas._zoom_target,6.0)
        canvas.reset_view()
        self.assertEqual(canvas._zoom,1.0)
        canvas.close()

    def test_reverse_orf_analysis_does_not_double_convert_coordinates(self):
        from ui.smart_tools_panel import ORFTab
        from core.engine import CoreEngine
        dna="GGG"+("ATG"+"AAA"*12+"TAA").translate(COMPLEMENT)[::-1]+"CCC"
        core=CoreEngine();core.new_sequence("synthetic",dna,"linear")
        panel=ORFTab(core);panel._min_len.setValue(30);panel._find()
        expected_end=3+42
        self.assertTrue(any(start==3 and end==expected_end and strand==-1 for start,end,strand,*_ in panel._orfs))
        panel.close()

if __name__=="__main__":unittest.main()
