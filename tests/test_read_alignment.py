"""Reference-coordinate display and linked navigation checks on synthetic reads."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
import random
from core.sequence import Sequence,COMPLEMENT
from smart_tools.coverage import review_reads


def reference():
    rng=random.Random(812)
    return "".join(rng.choice("ACGT") for _ in range(350))


class ReadAlignmentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_segments_preserve_reference_coordinates_and_indels(self):
        ref=reference()
        inserted=ref[30:80]+"AAA"+ref[80:150]
        deleted=ref[30:80]+ref[83:150]
        result=review_reads(ref,["insert","delete","reverse"],
                            [inserted,deleted,ref[30:150].translate(COMPLEMENT)[::-1]])
        from ui.read_alignment_view import ReadAlignmentView
        panel=ReadAlignmentView();panel.set_result(ref,result)
        self.assertEqual(len(panel.reads),3)
        self.assertEqual(panel.reads[0]["insertions_by_position"],{80:"AAA"})
        self.assertEqual(panel.reads[0]["cells"][80],ref[80])
        self.assertEqual([panel.reads[1]["cells"][i] for i in range(80,83)],["-"]*3)
        self.assertEqual("".join(panel.reads[2]["cells"].values()),ref[30:150])
        self.assertEqual(panel.difference_positions,[79,80,81,82])
        panel.close()

    def test_difference_navigation_wraps_and_read_filter_handles_duplicate_names(self):
        ref=reference();query=list(ref[30:150])
        for index in (20,70):query[index]=next(b for b in "ACGT" if b!=query[index])
        result=review_reads(ref,["same","same"],["".join(query),ref[30:150]])
        from ui.read_alignment_view import ReadAlignmentView
        panel=ReadAlignmentView();panel.set_result(ref,result)
        positions=[];panel.position_requested.connect(positions.append)
        panel.set_position(50);panel.jump_difference(1)
        panel.set_position(100);panel.jump_difference(1)
        panel.set_position(50);panel.jump_difference(-1)
        self.assertEqual(positions,[100,50,100])
        panel.selector.setCurrentIndex(2)
        self.assertEqual(panel.difference_positions,[])
        self.assertFalse(panel.next.isEnabled())
        self.assertEqual(len(panel.visible_reads()),1)
        panel.close()

    def test_viewer_link_render_hide_and_invalidation(self):
        from ui.sequence_viewer import SequenceViewer
        from PySide6.QtTest import QTest
        from PySide6.QtCore import Qt,QPoint
        ref=reference();result=review_reads(ref,["synthetic"],[ref[20:150]])
        viewer=SequenceViewer();viewer.resize(1100,750);viewer.set_sequence(Sequence(seq=ref))
        viewer.show();self.app.processEvents();viewer.set_read_alignment(result)
        self.app.processEvents()
        panel=viewer._read_alignment
        self.assertFalse(panel.isHidden())
        self.assertEqual(viewer._read_split.count(),2)
        viewer.goto(140);self.assertEqual(panel.canvas.position,140)
        self.assertFalse(panel.canvas.viewport().grab().isNull())
        target=panel.canvas.start+3
        QTest.mouseClick(panel.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,
                        QPoint(panel.canvas.gutter+3*panel.canvas.cell_width+2,40))
        self.assertEqual(viewer.caret(),target)
        panel.matches.setChecked(True);panel.highlight.setChecked(False)
        self.assertFalse(panel.canvas.viewport().grab().isNull())
        viewer._act_align.setChecked(False)
        self.assertTrue(panel.isHidden())
        self.assertIsNotNone(panel.result)
        viewer.sequence_edited(10)
        self.assertIsNotNone(panel.result)  # Refreshing unchanged DNA preserves saved placements.
        viewer.sequence.seq=ref[:10]+'A'+ref[10:]
        viewer.sequence.workspace={}
        viewer.sequence_edited(10)
        self.assertIsNone(panel.result)
        viewer.close()

    def test_main_window_show_in_sequence_and_document_isolation(self):
        from ui.main_window import MainWindow,NAV_SEQ
        window=MainWindow();tab=window.current_tab()
        ref=reference();tab.core.new_sequence("synthetic",ref,"linear")
        tab.core._set_dirty(False)
        window._open_coverage();dialog=tab._coverage_dialog
        result=review_reads(ref,["synthetic"],[ref[20:150]])
        dialog.completed(result);dialog.show_in_sequence()
        self.assertEqual(tab.nav_index(),NAV_SEQ)
        self.assertFalse(dialog.isVisible())
        self.assertIsNotNone(tab.seq_viewer._read_alignment.result)
        self.assertFalse(tab.core.dirty)
        second=window.new_tab()
        self.assertIsNone(second.seq_viewer._read_alignment.result)
        dialog.close()
        for index in range(window._tabs.count()):window._tabs.widget(index).core._set_dirty(False)
        window.close()

    def test_excluded_read_has_no_display_segments(self):
        repeat=reference()[:50]
        result=review_reads(repeat+"AAAA"+repeat,["repeat"],[repeat])
        self.assertEqual(result["reads"][0]["segments"],[])
        self.assertEqual(result["reads"][0]["insertions"],[])

    def test_small_panel_reveals_read_containing_next_difference(self):
        from ui.read_alignment_view import ReadAlignmentView
        ref=reference();query=list(ref[90:210])
        query[50]=next(b for b in "ACGT" if b!=query[50])
        result=review_reads(ref,["match","reverse difference"],
                            [ref[20:140],"".join(query).translate(COMPLEMENT)[::-1]])
        panel=ReadAlignmentView();panel.resize(1000,175)
        panel.set_result(ref,result);panel.show();self.app.processEvents()
        panel.position_requested.connect(panel.set_position)
        panel.set_position(0);panel.jump_difference(1)
        self.assertEqual(panel.canvas.position,140)
        self.assertGreater(panel.canvas.verticalScrollBar().value(),0)
        self.assertFalse(panel.canvas.viewport().grab().isNull())
        panel.close()


if __name__=="__main__":unittest.main()
