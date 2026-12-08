"""DNA documents and cloning families create only the requested workspaces."""
import os,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtCore import QCoreApplication,QEvent
from core.sequence import Sequence
from core.commands import InsertCommand
from ui.main_window import _FileTab,MainWindow,NAV_SEQ,NAV_CLONE

class LazyDocumentCloningTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):
        if hasattr(w,'_tabs'):
            for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        elif hasattr(w,'core'):w.core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_loading_editing_and_enzyme_updates_do_not_construct_cloning(self):
        tab=_FileTab();self.addCleanup(self.cleanup,tab)
        tab.core.set_sequence(Sequence(seq='ACGT'*50));tab._on_sites_changed({});tab.core.do(InsertCommand(2,'A'));tab.set_nav(NAV_SEQ)
        self.assertIsNone(tab._cloning_panel);tab.set_nav(NAV_CLONE)
        self.assertIsNotNone(tab._cloning_panel);self.assertEqual([i for i,_ in tab.cloning_panel._methods.created()],[0])
    def test_method_selection_retains_state_and_does_not_build_other_families(self):
        tab=_FileTab();self.addCleanup(self.cleanup,tab);tab.core.set_sequence(Sequence(seq='ACGT'*50))
        panel=tab.cloning_panel;self.assertEqual(panel._methods.created(),())
        g=panel._gibson;g._insert.name.setText('Retained donor');panel._choose_method(5)
        self.assertEqual([i for i,_ in panel._methods.created()],[0,5]);panel._choose_method(0)
        self.assertEqual(g._insert.name.text(),'Retained donor');self.assertIs(panel._tabs.currentWidget(),g)
    def test_dedicated_method_window_creates_requested_family_and_restores_it(self):
        w=MainWindow();self.addCleanup(self.cleanup,w);w.core.set_sequence(Sequence(seq='ACGT'*50))
        panel=w.current_tab().cloning_panel
        with patch('ui.main_window.QDialog.exec',return_value=QDialog.Rejected):w._show_cloning_tool(5)
        self.assertEqual([i for i,_ in panel._methods.created()],[5]);self.assertIs(panel._tabs.currentWidget(),panel._nebuilder)
        self.assertEqual(panel._method_choice.currentIndex(),5)

if __name__=='__main__':unittest.main()
