"""Interaction, recovery and complete evidence output for the new workflows."""
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import unittest,tempfile
from pathlib import Path
from unittest.mock import patch
from core.sequence import Sequence


class ExpansionUIFixture(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def window(self):
        from ui.main_window import MainWindow
        w=MainWindow();self.addCleanup(self.cleanup,w);return w

    def cleanup(self,w):
        from PySide6.QtWidgets import QMessageBox
        for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        for trace in list(getattr(w,'_trace_windows',[])):trace._close_approved=True;trace.close()
        with patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.Discard):w.close()
        from PySide6.QtCore import QCoreApplication,QEvent
        w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def trace(self,w):
        from core.chromatogram import Chromatogram
        return w._show_trace(record=Chromatogram('fixture','ACGT',[1,3,5,7],[30]*4,{b:list(range(10)) for b in 'ACGT'}))

