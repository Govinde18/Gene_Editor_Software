"""First-shown auxiliary editor windows fit without constraining later user sizing."""
import unittest
from unittest.mock import patch
from PySide6.QtCore import QEvent,QCoreApplication
from PySide6.QtWidgets import QApplication,QMainWindow,QDialog,QFileDialog
from ui.window_geometry import install_owned_window_bounds


class OwnedWindowBoundsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def owner(self):
        owner=QMainWindow();install_owned_window_bounds(owner);self.addCleanup(self.dispose,owner);return owner

    def test_owned_dialog_and_document_fit_on_first_show(self):
        owner=self.owner()
        for cls in (QDialog,QMainWindow):
            window=cls(owner);window.setMinimumSize(300,200);window.resize(1200,900);window.show();self.app.processEvents()
            work=window.screen().availableGeometry();self.assertTrue(window.property('_gge_screen_fitted'))
            self.assertLessEqual(window.height(),work.height()-48);self.assertLessEqual(window.width(),work.width()-16)
            self.assertTrue(work.contains(window.frameGeometry()))
            self.dispose(window)

    def test_user_resizing_is_retained_on_later_show(self):
        owner=self.owner();window=QDialog(owner);window.resize(1200,900);window.show();self.app.processEvents()
        window.hide();window.resize(900,850)
        with patch('ui.window_geometry.fit_to_screen') as fit:
            window.show();self.app.processEvents();fit.assert_not_called()
        # Windows may adjust the native frame by a few pixels. The editor must
        # neither refit this request nor return it to the first-show 768px cap.
        self.assertGreaterEqual(window.height(),800)

    def test_unrelated_windows_and_native_file_dialogs_are_excluded(self):
        owner=self.owner();window=QDialog();self.addCleanup(self.dispose,window);window.show();self.app.processEvents()
        self.assertFalse(window.property('_gge_screen_fitted'))
        file_dialog=QFileDialog(owner);file_dialog.setOption(QFileDialog.DontUseNativeDialog,True);file_dialog.show();self.app.processEvents()
        self.assertFalse(file_dialog.property('_gge_screen_fitted'));file_dialog.reject()

    def test_installation_is_idempotent(self):
        owner=self.owner();guard=owner._owned_window_bounds;install_owned_window_bounds(owner)
        self.assertIs(owner._owned_window_bounds,guard)
