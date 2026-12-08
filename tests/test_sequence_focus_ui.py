"""Focus hides reference intervals without cropping DNA or selecting hidden bases."""
import os,unittest,copy
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from unittest.mock import patch
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPoint,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.engine import CoreEngine
from core.features import Feature
from ui.sequence_viewer import SequenceViewer


class SequenceFocusUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.core=CoreEngine();self.core.set_sequence(Sequence(name='Generated focus',seq='ACGT'*1500,topology='circular',features=[Feature(name='Focus feature',start=3010,end=3120)]))
        self.viewer=SequenceViewer(self.core);self.viewer.set_core(self.core);self.viewer.set_sequence(self.core.sequence)
        self.core.subscribe('sequence_edited',lambda source,command:self.viewer.sequence_edited(command.position))
        self.viewer.resize(1000,650);self.viewer.show();self.app.processEvents();self.c=self.viewer.canvas();self.c.set_line_width(60);self.c.setFocus()
    def tearDown(self):
        self.viewer.close();self.viewer.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_selection_opens_focus_with_original_coordinates_and_compact_scroll(self):
        self.c.select_range(3010,3120);before=copy.deepcopy(self.core.sequence.to_dict());oldheight=self.c._line_offsets[-1]
        self.viewer.focus_region();self.app.processEvents();region=self.c._focus_region
        self.assertEqual((region.start,region.end),(3010,3120));self.assertEqual(self.c._focus_lines,[50,51])
        self.assertEqual(self.c.first_visible_line(),50);self.assertLess(self.c._line_offsets[-1],oldheight/10)
        self.assertEqual(self.viewer._focus_controls.start.value(),3011);self.assertEqual(self.viewer._focus_controls.length.text(),'110 bp')
        self.assertFalse(self.viewer._focus_controls.isHidden());self.assertEqual(self.core.sequence.to_dict(),before);self.assertFalse(self.core.dirty)
        self.assertFalse(self.viewer.grab().isNull())

    def test_wrapped_focus_shows_both_ends_but_hides_middle(self):
        self.c.set_focus_region(5910,90);self.app.processEvents()
        self.assertEqual(self.c._focus_lines,[0,1,98,99]);self.assertEqual(list(self.c.visible_line_indices()),[0,1,98,99])
        self.assertEqual(self.c.line_at_content_y(self.c._line_offsets[98]),98)
        self.c._sel=(20,5960);self.c._selection_parts=[];self.c._selection_focus=self.c._focus_region
        self.assertEqual(self.c.selected_ranges(),[(20,90),(5910,5960)]);self.assertIsNone(self.c.selection())
        self.assertEqual(self.c.selected_text(),self.core.seq_str[20:90]+self.core.seq_str[5910:5960]);self.assertTrue(self.c.annotation_edit_blocked())
        self.assertFalse(self.viewer.grab().isNull())

    def test_changing_and_closing_focus_preserves_an_existing_selection(self):
        self.c.select_range(180,330);text=self.c.selected_text()
        self.c.set_focus_region(180,330);self.c.set_focus_region(5910,90)
        self.assertEqual(self.c.selected_ranges(),[(180,330)]);self.assertEqual(self.c.selected_text(),text)
        self.c.set_focus_region();self.assertEqual(self.c.selected_ranges(),[(180,330)])

    def test_mouse_hit_at_boundary_clamps_to_focused_bases(self):
        self.c.set_focus_region(3010,3030);self.app.processEvents();line=50
        y=round(self.c.line_view_y(line)+self.c.line_geometry(line).top_offset+2)
        self.assertEqual(self.c._pos_at(QPoint(self.c._x_for_index(0),y)),3010)
        self.assertEqual(self.c._pos_at(QPoint(self.c._x_for_index(50),y)),3030)
        QTest.mouseClick(self.c.viewport(),Qt.LeftButton,pos=QPoint(self.c._x_for_index(20),y));self.assertEqual(self.c.caret(),3020)

    def test_arrow_navigation_skips_hidden_middle_and_shift_selects_only_visible_dna(self):
        self.c.set_focus_region(5910,90);self.c.set_caret(90)
        QTest.keyClick(self.c,Qt.Key_Right,Qt.ShiftModifier)
        self.assertEqual(self.c.caret(),5910);self.assertEqual(self.c.selected_ranges(),[])
        QTest.keyClick(self.c,Qt.Key_Right,Qt.ShiftModifier)
        self.assertEqual(self.c.selected_ranges(),[(5910,5911)])
        self.c.set_caret(80);self.c._anchor=80
        QTest.keyClick(self.c,Qt.Key_Right,Qt.ShiftModifier|Qt.AltModifier)
        self.assertEqual(self.c.selected_ranges(),[(80,83)])

    def test_editing_and_goto_outside_focus_restore_full_document_view(self):
        self.c.set_focus_region(3010,3120);self.viewer.toggle_edit_mode();self.assertIsNone(self.c._focus_region)
        self.viewer.toggle_edit_mode();self.c.set_focus_region(3010,3120);self.c.set_caret(10)
        self.assertIsNone(self.c._focus_region);self.assertEqual(self.c.caret(),10)

    def test_deleting_at_focus_boundary_cannot_delete_hidden_base(self):
        self.c.set_focus_region(3010,3120);self.c.set_caret(3120)
        from ui.insert_bases_dialog import InsertBasesDialog
        with patch.object(InsertBasesDialog,'exec',side_effect=AssertionError('Hidden base must not be edited')):QTest.keyClick(self.c,Qt.Key_Delete)
        self.assertEqual(len(self.core.sequence),6000);self.assertFalse(self.core.can_undo)

    def test_rewrapping_and_font_change_keep_same_focus_region(self):
        self.c.set_focus_region(3010,3120);region=self.c._focus_region
        for width,size in ((40,14),(90,10),(60,12)):
            self.c.set_line_width(width);self.c.set_font_size(size);self.app.processEvents()
            self.assertEqual(self.c._focus_region,region);self.assertEqual(self.c._focus_lines,region.line_indices(width))
            self.assertFalse(self.viewer.grab().isNull())

    def test_close_restores_full_view_and_new_document_clears_focus(self):
        self.c.select_range(3010,3120);self.viewer.focus_region();self.viewer._focus_controls.close_button.click()
        self.assertTrue(self.viewer._focus_controls.isHidden());self.assertIsNone(self.c._focus_region)
        self.assertEqual(self.c.selected_ranges(),[(3010,3120)]);self.assertGreater(self.c._line_offsets[-1],1000)
        self.c.set_focus_region(3010,3120);self.viewer.set_sequence(Sequence(seq='A'*30,topology='linear'));self.assertIsNone(self.c._focus_region)

    def test_workspace_roundtrip_and_invalid_saved_focus(self):
        from ui.main_window import MainWindow
        from tests.test_window_view_shortcuts import Store
        from core.workspace_state import capture_tab,restore_tab,validate_workspace
        with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
        try:
            tab=window.current_tab();tab.core.set_sequence(self.core.sequence.clone());tab.seq_viewer.canvas().set_focus_region(5910,90)
            state=capture_tab(tab);self.assertEqual(state['focus'],dict(visible=True,region=[5910,90]))
            tab.seq_viewer.canvas().set_focus_region();restore_tab(tab,state)
            self.assertEqual(tab.seq_viewer.canvas()._focus_region.ranges,[(0,90),(5910,6000)])
            self.assertFalse(tab.seq_viewer._focus_controls.isHidden());self.assertFalse(tab.core.dirty)
            for region in ([0,6001],[True,50],[-1,50],[0],['1',50]):
                broken=copy.deepcopy(state);broken['focus']['region']=region
                with self.assertRaises(ValueError):validate_workspace(broken,tab.core.seq_str)
            tab.core.sequence.topology='linear';before=tab.seq_viewer.canvas()._focus_region
            with self.assertRaises(ValueError):restore_tab(tab,state)
            self.assertEqual(tab.seq_viewer.canvas()._focus_region,before)
        finally:
            tab.core._set_dirty(False);window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_focus_shortcut_stays_in_cloning_preview(self):
        from ui.main_window import MainWindow,NAV_CLONE
        from tests.test_window_view_shortcuts import Store
        with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
        try:
            window.core.set_sequence(self.core.sequence.clone());window.show();window.activateWindow();tab=window.current_tab();tab.set_nav(NAV_CLONE)
            preview=tab.cloning_panel._gibson._workflow.previews[0];preview.views.setCurrentIndex(1);self.app.processEvents()
            preview.viewer.select_range(3010,3120);preview.viewer.canvas().setFocus();self.app.processEvents()
            QTest.keyClick(preview.viewer.canvas(),Qt.Key_Z,Qt.ControlModifier|Qt.AltModifier);self.app.processEvents()
            self.assertEqual(tab.nav_index(),NAV_CLONE);self.assertIsNotNone(preview.viewer.canvas()._focus_region)
            self.assertIsNone(tab.seq_viewer.canvas()._focus_region)
            from ui.insert_bases_dialog import InsertBasesDialog
            before=copy.deepcopy(window.core.sequence.to_dict())
            with patch.object(InsertBasesDialog,'exec',side_effect=AssertionError('Must not edit hidden source from a preview')):
                QTest.keyClick(preview.viewer.canvas(),Qt.Key_I,Qt.ControlModifier)
                QTest.keyClick(preview.viewer.canvas(),Qt.Key_F2)
            self.assertEqual(tab.nav_index(),NAV_CLONE);self.assertFalse(tab.seq_viewer.is_edit_mode());self.assertEqual(window.core.sequence.to_dict(),before)
            window.menuBar().setFocus();self.app.processEvents()
            with patch.object(InsertBasesDialog,'exec',side_effect=AssertionError('Menus must not edit a hidden source')):
                window._insert_dialog();window._toggle_edit_mode()
            self.assertFalse(tab.seq_viewer.is_edit_mode());self.assertEqual(tab.nav_index(),NAV_CLONE)
            old=preview.viewer._act_prim.isChecked();main=tab.seq_viewer._act_prim.isChecked();window._toggle_display('primers')
            self.assertEqual(preview.viewer._act_prim.isChecked(),not old);self.assertEqual(tab.seq_viewer._act_prim.isChecked(),main);self.assertEqual(tab.nav_index(),NAV_CLONE)
        finally:
            window.core._set_dirty(False);window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


if __name__=='__main__':unittest.main()
