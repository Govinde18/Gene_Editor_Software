"""Visible width controls follow keyboard changes and survive saved view state."""
import copy
import unittest
from unittest.mock import patch
from PySide6.QtCore import Qt,QCoreApplication,QEvent,QPoint,QPointF
from PySide6.QtGui import QWheelEvent
from PySide6.QtWidgets import QApplication,QInputDialog
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.view_state import validate_display
from ui.sequence_viewer import SequenceViewer


class SequenceLineControlTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def viewer(self):
        v=SequenceViewer();v.resize(1050,650);v.set_sequence(Sequence(seq='ACGT'*4000));v.show();self.app.processEvents()
        self.addCleanup(self.dispose,v);return v,v.canvas(),v._line_controls

    def test_visible_buttons_toggle_and_remember_the_last_fixed_width(self):
        v,c,controls=self.viewer();v.select_range(100,170);before=copy.deepcopy(v.sequence.to_dict());selected=v.get_selected_ranges()
        controls.fixed.click();self.assertEqual(c._fixed_width,60);self.assertTrue(controls.fixed.isChecked());self.assertFalse(controls.wrap.isChecked())
        c.set_line_width(65);controls.wrap.click();self.assertIsNone(c._fixed_width)
        controls.fixed.click();self.assertEqual(c._fixed_width,65);self.assertIn('65',controls.fixed.text())
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.sequence.to_dict(),before)

    def test_keyboard_width_adjustment_updates_both_controls_and_custom_menu(self):
        v,c,controls=self.viewer();c.set_line_width(60)
        QTest.keyClick(c,Qt.Key_Up,Qt.ControlModifier)
        self.assertEqual(c._fixed_width,61);self.assertIn('61',controls.fixed.text());self.assertTrue(controls.custom.isChecked())
        self.assertFalse(any(action.isChecked() for action in v._width_group.actions()))

    def test_custom_dialog_cancel_and_accept(self):
        v,c,controls=self.viewer()
        with patch.object(QInputDialog,'getInt',return_value=(65,False)):controls.choose_custom()
        self.assertIsNone(c._fixed_width)
        with patch.object(QInputDialog,'getInt',return_value=(65,True)):controls.choose_custom()
        self.assertEqual(c._bases_per_line,65)
        for bad in (True,9,1001,60.5,'60'):
            with self.assertRaises(ValueError):c.set_line_width(bad)
            with self.assertRaises(ValueError):validate_display(dict(version=1,width=bad))

    def test_custom_width_round_trips_with_controls_and_source_unchanged(self):
        from ui.main_window import _FileTab
        from ui.view_state import capture_display,restore_display
        tab=_FileTab();self.addCleanup(self.dispose,tab);tab.seq_viewer.canvas().set_line_width(73)
        data=capture_display(tab);self.assertEqual(data['width'],73)
        tab.seq_viewer.canvas().set_line_width(None);restore_display(tab,data)
        self.assertEqual(tab.seq_viewer.canvas()._fixed_width,73);self.assertTrue(tab.seq_viewer._line_controls.custom.isChecked())

    def test_horizontal_touchpad_and_shift_wheel_scroll_wide_lines(self):
        v,c,controls=self.viewer();c.set_line_width(1000);v.select_range(30,50);selected=v.get_selected_ranges()
        def wheel(pixel,angle,mods=Qt.NoModifier):
            e=QWheelEvent(QPointF(100,100),QPointF(c.mapToGlobal(QPoint(100,100))),pixel,angle,Qt.NoButton,mods,Qt.NoScrollPhase,False)
            QApplication.sendEvent(c.viewport(),e)
        wheel(QPoint(-80,0),QPoint());self.assertEqual(c.horizontalScrollBar().value(),80)
        wheel(QPoint(),QPoint(0,-120),Qt.ShiftModifier);self.assertGreater(c.horizontalScrollBar().value(),80)
        self.assertEqual(c.verticalScrollBar().value(),0);self.assertEqual(v.get_selected_ranges(),selected)
