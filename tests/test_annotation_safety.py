import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from unittest.mock import patch
from PySide6.QtCore import Qt,QPoint
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QDialog
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.main_window import MainWindow,NAV_SEQ


class AnnotationSafetyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.window=MainWindow();self.addCleanup(self.window.deleteLater)
        self.feature=Feature(name="selected feature",start=3,end=12)
        self.dna="ACGT"*20
        self.window.core.set_sequence(Sequence(seq=self.dna,features=[self.feature],topology="linear"))
        self.viewer=self.window.current_viewer();self.canvas=self.viewer.canvas()

    def test_delete_annotation_then_explicit_dna_and_undo_both(self):
        self.viewer.select_feature(self.feature);self.canvas.set_edit_mode(True)
        QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.window.core.seq_str,self.dna)

        self.assertEqual(self.window.core.sequence.features,[])
        self.assertEqual(self.viewer.get_selected_range(),(3,12))
        QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.window.core.seq_str,self.dna[:3]+self.dna[12:])
        self.window.core.undo();self.window.core.undo()
        self.assertEqual(self.window.core.seq_str,self.dna)
        self.assertEqual(self.window.core.sequence.features[0].name,"selected feature")

    def test_annotation_selection_blocks_typing_paste_and_cut_until_dna_is_selected(self):
        self.viewer.select_feature(self.feature);self.canvas.set_edit_mode(True)
        QTest.keyClicks(self.canvas,"AT")
        self.app.clipboard().setText("AAAA");self.canvas.paste();self.window._cut_selection()
        self.assertEqual(self.window.core.seq_str,self.dna);self.assertFalse(self.window.core.can_undo)
        self.viewer.select_range(3,12);QTest.keyClicks(self.canvas,"A")
        self.assertEqual(self.window.core.seq_str,self.dna[:3]+"A"+self.dna[12:])

    def test_double_click_feature_opens_editor_in_sequence_view(self):
        self.window.show();self.window.current_tab().set_nav(NAV_SEQ);self.app.processEvents()
        _,rect=next(self.canvas._feature_geometry(0,self.canvas._bases_per_line))
        point=QPoint(round(rect.center().x()),round(rect.center().y()))
        feature=self.feature
        class AcceptedEdit:
            def __init__(self,**kwargs):pass
            def exec(self):return QDialog.Accepted
            def get_feature(self):return feature.copy(name="Edited from Sequence")
        with patch("ui.main_window.FeatureEditDialog",AcceptedEdit):
            QTest.mouseDClick(self.canvas.viewport(),Qt.LeftButton,Qt.NoModifier,point)
        self.assertEqual(self.window.core.sequence.features[0].name,"Edited from Sequence")
        self.assertEqual(self.window.current_tab().nav_index(),NAV_SEQ)
        self.assertEqual(self.window.core.seq_str,self.dna)
        QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.window.core.sequence.features,[])
        self.assertEqual(self.window.core.seq_str,self.dna)

    def test_primer_delete_removes_only_primer_and_is_undoable(self):
        primer=Primer(name="primer",sequence=self.dna[4:16],start=4,end=16)
        self.window.core.sequence.primers=[primer]
        self.window.core.primers_modified();self.canvas._select_primer(primer,scroll=False)
        class AcceptedPrimerEdit:
            def __init__(self,**kwargs):pass
            def deleteLater(self):pass
            def exec(self):return QDialog.Accepted
            def values(self):return "edited primer",primer.sequence,""
        with patch("ui.primer_panel.PrimerEditDialog",AcceptedPrimerEdit):
            self.window.current_tab().primer_panel.my_primers._edit_primer(primer)
        QTest.keyClick(self.canvas,Qt.Key_Delete)
        self.assertEqual(self.window.core.sequence.primers,[])
        self.assertEqual(self.window.core.seq_str,self.dna)
        self.window.core.undo();self.assertEqual(self.window.core.sequence.primers[0].name,"edited primer")


if __name__=="__main__":unittest.main()
