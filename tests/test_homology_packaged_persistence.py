"""Exercise packaged persistence assertions in source regression as well."""
import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtCore import QCoreApplication,QEvent
from core.homology_annotation_smoke import run

class HomologyPackagedPersistenceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def test_retained_and_new_primers_roundtrip_in_each_homology_workflow(self):
        parent=QWidget();parent.show();parent.activateWindow();self.app.processEvents()
        try:
            checks=run(parent)
            self.assertEqual(len(checks),4)
        finally:
            parent.close();parent.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_method_and_single_strand_packaged_checks_also_run_in_source(self):
        from core.homology_method_smoke import run as run_methods
        parent=QWidget();parent.show();parent.activateWindow();self.app.processEvents()
        try:self.assertEqual(len(run_methods(parent)),6)
        finally:
            parent.close();parent.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

if __name__=='__main__':unittest.main()
