"""Split layouts retain source, selection, per-orientation proportions and state."""
import copy
import unittest
from PySide6.QtCore import Qt, QCoreApplication, QEvent
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.features import Feature
from core.view_state import validate_display


class SplitLayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.app=QApplication.instance() or QApplication([])

    def tab(self):
        from ui.main_window import _FileTab
        tab=_FileTab(); tab.resize(1300,900)
        tab.core.set_sequence(Sequence(name='Generated split review',seq='ACGT'*1500,
            features=[Feature(name='Generated region',start=500,end=900)]))
        tab.core._set_dirty(False);tab.show();self.app.processEvents()
        self.addCleanup(self.dispose,tab);return tab

    def dispose(self,tab):
        tab.core._set_dirty(False);tab.close();tab.deleteLater()
        QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_both_arrangements_preserve_linked_selection_and_biological_records(self):
        tab=self.tab();before=copy.deepcopy(tab.core.sequence.to_dict())
        tab.seq_viewer.select_range(501,701)
        selected=tab.seq_viewer.get_selected_ranges()
        for mode,orientation in (('side-by-side',Qt.Horizontal),('top-bottom',Qt.Vertical)):
            tab._split_layout.set_mode(mode);self.app.processEvents()
            self.assertTrue(tab._split_view);self.assertEqual(tab._left_split.orientation(),orientation)
            self.assertFalse(tab.map.isHidden());self.assertFalse(tab.seq_viewer.isHidden())
            self.assertEqual(tab.seq_viewer.get_selected_ranges(),selected)
            self.assertEqual(tab.core.sequence.to_dict(),before);self.assertFalse(tab.core.dirty)

    def test_each_arrangement_remembers_its_own_dragged_proportions(self):
        tab=self.tab();layout=tab._split_layout
        layout.set_mode('side-by-side');tab._left_split.setSizes([420,800]);layout.remember()
        side=layout.ratios['side-by-side'][:]
        layout.set_mode('top-bottom');tab._left_split.setSizes([330,500]);layout.remember()
        top=layout.ratios['top-bottom'][:]
        layout.set_mode('side-by-side');self.app.processEvents()
        self.assertEqual(layout.ratios['side-by-side'],side)
        self.assertEqual(layout.ratios['top-bottom'],top)
        tab.set_split_view(False);tab.set_split_view(True);self.app.processEvents()
        actual=tab._left_split.sizes()
        self.assertAlmostEqual(actual[0]/sum(actual),side[0]/1000,delta=.015)

    def test_display_roundtrip_restores_orientation_without_resetting_other_view_controls(self):
        from ui.view_state import capture_display,restore_display
        first=self.tab();first._split_layout.set_mode('side-by-side')
        first.seq_viewer._act_comp.setChecked(False)
        saved=capture_display(first);other=self.tab();restore_display(other,saved);self.app.processEvents()
        self.assertTrue(other._split_view);self.assertEqual(other._split_layout.mode,'side-by-side')
        self.assertEqual(other._left_split.orientation(),Qt.Horizontal)
        self.assertFalse(other.seq_viewer._act_comp.isChecked());self.assertFalse(other.core.dirty)

    def test_old_display_records_default_to_top_bottom_and_invalid_values_fail(self):
        from ui.view_state import capture_display,restore_display
        tab=self.tab();saved=capture_display(tab)
        saved.pop('split_orientation');saved.pop('split_ratios');saved['split_view']=True
        tab._split_layout.set_mode('side-by-side');restore_display(tab,saved)
        self.assertEqual(tab._left_split.orientation(),Qt.Vertical)
        for key,value in (('split_orientation','diagonal'),('split_ratios',{'side-by-side':[0,1000]}),
                          ('split_ratios',{'top-bottom':[500,True]}),('split_ratios',{'unknown':[500,500]})):
            invalid=dict(saved);invalid[key]=value
            with self.subTest(key=key,value=value),self.assertRaises(ValueError):validate_display(invalid)

    def test_changing_layout_reuses_one_theme_binding_and_menu_tracks_the_active_arrangement(self):
        tab=self.tab();binding=tab._split_button._gge_icon_binding
        for _ in range(4):
            for mode in ('side-by-side','top-bottom'):
                tab._split_layout.actions[mode].trigger()
                self.assertTrue(tab._split_layout.actions[mode].isChecked())
                self.assertIs(tab._split_button._gge_icon_binding,binding)
        self.assertTrue(tab._split_button.isChecked())

    def test_other_document_views_can_be_opened_without_losing_the_split_arrangement(self):
        from ui.main_window import NAV_FEAT,NAV_SEQ
        tab=self.tab();tab._split_layout.set_mode('side-by-side');tab.set_nav(NAV_FEAT)
        self.assertTrue(tab._left_split.isHidden())
        tab.set_nav(NAV_SEQ);self.app.processEvents()
        self.assertFalse(tab._left_split.isHidden());self.assertFalse(tab.map.isHidden())
        self.assertEqual(tab._left_split.orientation(),Qt.Horizontal)
