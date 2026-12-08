"""Checked glyphs match neutral navigation strips and filled preview controls."""
import unittest
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtGui import QIcon,QColor
from ui import theme


class NavigationIconContrastTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def assert_ink(self,button,expected):
        image=button.icon().pixmap(32,32,QIcon.Normal,QIcon.On).toImage();target=QColor(expected)
        colors=[image.pixelColor(x,y) for x in range(image.width()) for y in range(image.height()) if image.pixelColor(x,y).alpha()>150]
        self.assertTrue(colors)
        self.assertTrue(all(max(abs(color.red()-target.red()),abs(color.green()-target.green()),abs(color.blue()-target.blue()))<=3 for color in colors))

    def test_checked_icons_use_readable_ink_on_both_navigation_backgrounds(self):
        from ui.main_window import _FileTab
        from ui.sequence_viewer import SequenceViewer
        original=theme.is_dark();self.addCleanup(theme.set_dark,original)
        tab=_FileTab();viewer=SequenceViewer();self.addCleanup(self.dispose,tab);self.addCleanup(self.dispose,viewer)
        for dark in (False,True):
            theme.set_dark(dark)
            for button in (tab._split_button,tab.seq_viewer._line_controls.wrap,tab.seq_viewer._line_controls.fixed):
                self.assertTrue(button.property('neutralCheckedIcon'));self.assert_ink(button,theme.c('accent'))
            self.assertFalse(viewer._line_controls.wrap.property('neutralCheckedIcon'))
            self.assert_ink(viewer._line_controls.wrap,theme.c('accent_text'))
