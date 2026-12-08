"""Real menu shortcuts and desktop geometry on generated, isolated documents."""
import unittest
from unittest.mock import patch
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QEvent,QCoreApplication,QRect,QSize
from PySide6.QtTest import QTest
from core.sequence import Sequence
from ui.window_geometry import bounded_geometry


class Store:
    def __init__(self):self.values={}
    def value(self,key,default=None,type=None):
        value=self.values.get(key,default);return type(value) if type else value
    def setValue(self,key,value):self.values[key]=value


class WindowViewShortcutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def window(self):
        from ui.main_window import MainWindow
        with patch('ui.main_window.QSettings',return_value=Store()):w=MainWindow()
        w.core.set_sequence(Sequence(name='Generated shortcut review',seq='ACGT'*1000));w.core._set_dirty(False)
        w.show();w.activateWindow();self.app.processEvents();QTest.qWait(40);self.addCleanup(self.dispose,w);return w,w.current_tab()

    def dispose(self,w):
        for index in range(w._tabs.count()):w._tabs.widget(index).core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_geometry_fits_work_area_and_recovers_an_old_monitor_position(self):
        work=QRect(0,0,1536,816);minimum=QSize(1180,720)
        for original in (QRect(0,0,1500,920),QRect(-2000,100,1500,920),QRect(3000,100,1200,750)):
            result=bounded_geometry(original,work,minimum)
            self.assertTrue(work.contains(result));self.assertLessEqual(result.height(),768)
            self.assertGreaterEqual(result.width(),1180);self.assertGreaterEqual(result.height(),720)
        negative=QRect(-1920,0,1920,1040)
        self.assertTrue(negative.contains(bounded_geometry(QRect(-1800,50,1300,800),negative,minimum)))

    def test_initial_native_window_and_bottom_controls_fit_the_desktop(self):
        w,tab=self.window();work=w.screen().availableGeometry()
        if self.app.platformName()=='windows':
            self.assertTrue(work.contains(w.frameGeometry()),f'{work.getRect()} vs {w.frameGeometry().getRect()}')
        else:
            # The offscreen driver's 800px virtual screen cannot represent this
            # desktop app's supported minimum width; still verify vertical fit.
            self.assertGreaterEqual(w.width(),w.minimumWidth())
        self.assertLessEqual(w.height(),work.height()-48)

    def test_actual_zoom_and_normal_shortcuts_keep_selection_and_target_sequence(self):
        w,tab=self.window();tab.set_nav(1);v=tab.seq_viewer;c=v.canvas();v.select_range(100,180);c.setFocus();self.app.processEvents()
        selected=v.get_selected_ranges();zoom=tab.map.canvas._zoom_target
        QTest.keyClick(c,Qt.Key_Equal,Qt.ControlModifier);self.app.processEvents();self.assertEqual(c._font.pointSize(),14)
        QTest.keyClick(c,Qt.Key_Minus,Qt.ControlModifier);self.app.processEvents();self.assertEqual(c._font.pointSize(),12)
        c.set_font_size(18);QTest.keyClick(c,Qt.Key_0,Qt.ControlModifier);self.app.processEvents();self.assertEqual(c._font.pointSize(),12)
        self.assertEqual(tab.map.canvas._zoom_target,zoom);self.assertEqual(v.get_selected_ranges(),selected);self.assertFalse(tab.core.dirty)

    def test_font_menu_can_be_reopened_on_map_without_losing_normal_shortcut(self):
        w,tab=self.window()
        font=w._sequence_font_menu
        tab.set_nav(0);font.aboutToShow.emit();self.assertIn('Open a Sequence View',[action.text() for action in font.actions()])
        tab.set_nav(1);c=tab.seq_viewer.canvas();c.set_font_size(18);c.setFocus();self.app.processEvents()
        QTest.keyClick(c,Qt.Key_0,Qt.ControlModifier);self.app.processEvents();self.assertEqual(c._font.pointSize(),12)
        font.aboutToShow.emit();self.assertIn('Normal',[action.text() for action in font.actions()])
        font.aboutToShow.emit();normal=next(action for action in font.actions() if action.text()=='Normal')
        self.assertTrue(normal.isChecked());self.assertEqual(sum(action.text()=='Normal' for action in font.actions()),1)
