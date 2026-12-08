"""Map single-click selection stays visible so double-click editing is reachable."""
import unittest,copy
from unittest.mock import patch
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from ui.main_window import _FileTab,NAV_MAP,NAV_SEQ


class MapFeatureInteractionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,tab):
        tab.core._set_dirty(False);tab.close();tab.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def tab(self,wrapped=False):
        feature=Feature(name='Generated selected feature',type='gene',start=900 if wrapped else 200,end=80 if wrapped else 400)
        tab=_FileTab();tab.core.set_sequence(Sequence(name='Generated map interactions',seq='ACGT'*250,topology='circular',features=[feature]));tab.core._set_dirty(False)
        tab.resize(1300,850);tab.set_nav(NAV_MAP);tab.show();self.app.processEvents();tab.map.canvas.grab();self.addCleanup(self.dispose,tab)
        c=tab.map.canvas;x,y,r=c._geometry();base=950 if wrapped else 300
        point=c._polar(x,y,r+12,c._bp_to_angle(base,len(tab.core.sequence))).toPoint()
        self.assertIs(c._feature_at(point),feature);return tab,feature,point

    def test_single_click_keeps_map_and_selects_the_feature_dna(self):
        tab,feature,point=self.tab();before=copy.deepcopy(tab.core.sequence.to_dict())
        QTest.mouseClick(tab.map.canvas,Qt.LeftButton,pos=point);self.app.processEvents()
        self.assertEqual(tab.nav_index(),NAV_MAP);self.assertTrue(tab.map.isVisible())
        self.assertEqual(tab.seq_viewer.get_selected_ranges(),[(200,400)]);self.assertIs(tab.map.canvas._selected_feature,feature)
        self.assertEqual(tab.core.sequence.to_dict(),before);self.assertFalse(tab.core.dirty)

    def test_double_click_after_selection_reaches_feature_editor_without_changing_source(self):
        tab,feature,point=self.tab();before=copy.deepcopy(tab.core.sequence.to_dict())
        QTest.mouseClick(tab.map.canvas,Qt.LeftButton,pos=point)
        with patch('ui.main_window.FeatureEditDialog') as dialog:
            dialog.return_value.exec.return_value=QDialog.Rejected
            QTest.mouseDClick(tab.map.canvas,Qt.LeftButton,pos=point)
            dialog.assert_called_once();self.assertIs(dialog.call_args.kwargs['feature'],feature)
        self.assertEqual(tab.nav_index(),NAV_MAP);self.assertEqual(tab.core.sequence.to_dict(),before)

    def test_origin_feature_click_keeps_both_true_ranges(self):
        tab,feature,point=self.tab(True);QTest.mouseClick(tab.map.canvas,Qt.LeftButton,pos=point)
        self.assertEqual(tab.seq_viewer.get_selected_ranges(),[(900,1000),(0,80)])
        self.assertEqual(tab.nav_index(),NAV_MAP)

    def test_map_selection_does_not_close_a_split_sequence_pane(self):
        tab,feature,point=self.tab();tab.set_nav(NAV_SEQ);tab._split_layout.set_mode('side-by-side');self.app.processEvents()
        c=tab.map.canvas;x,y,r=c._geometry();point=c._polar(x,y,r+12,c._bp_to_angle(300,len(tab.core.sequence))).toPoint()
        QTest.mouseClick(c,Qt.LeftButton,pos=point);self.app.processEvents()
        self.assertEqual(tab.nav_index(),NAV_SEQ);self.assertTrue(tab.map.isVisible() and tab.seq_viewer.isVisible())
        self.assertEqual(tab.seq_viewer.get_selected_ranges(),[(200,400)])
