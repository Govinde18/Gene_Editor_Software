import unittest,copy
from unittest.mock import patch
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent,Qt
from core.sequence import Sequence
from ui.main_window import _FileTab,MainWindow,NAV_MAP
from tests.test_window_view_shortcuts import Store

class SelectionStatusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def dispose(self,w):
        if isinstance(w,MainWindow):
            for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_wrapped_map_selection_reports_true_coordinates_and_length_without_edits(self):
        tab=_FileTab();self.addCleanup(self.dispose,tab);tab.core.set_sequence(Sequence(name='Generated status',seq='ACGT'*250,topology='circular'));tab.core._set_dirty(False)
        before=copy.deepcopy(tab.core.sequence.to_dict());signals=[];tab.selection_status_changed.connect(lambda:signals.append(True))
        tab._on_map_selection([(900,1000),(0,50)]);text=tab.status_text()
        self.assertIn('901–1,000, 1–50 (150 bp)',text);self.assertTrue(signals);self.assertEqual(tab.nav_index(),NAV_MAP)
        self.assertEqual(tab.core.sequence.to_dict(),before);self.assertFalse(tab.core.dirty)
    def test_only_active_document_updates_the_plain_text_status_line(self):
        with patch('ui.main_window.QSettings',return_value=Store()):w=MainWindow()
        self.addCleanup(self.dispose,w);first=w.current_tab();first.core.set_sequence(Sequence(seq='ACGT'*250));first.core._set_dirty(False)
        second=w.new_tab(sequence=Sequence(seq='ACGT'*300));before=w._status_label.text()
        first.seq_viewer.select_range(100,160);self.assertEqual(w._status_label.text(),before)
        w._tabs.setCurrentWidget(first);self.assertIn('101–160 (60 bp)',w._status_label.text());self.assertEqual(w._status_label.textFormat(),Qt.PlainText)
    def test_many_segments_keep_a_bounded_summary_and_exact_total(self):
        tab=_FileTab();self.addCleanup(self.dispose,tab);tab.core.set_sequence(Sequence(name='Generated status',seq='ACGT'*250))
        parts=[(i*20,i*20+5) for i in range(20)];tab._on_map_selection(parts);text=tab.status_text()
        self.assertIn('+17 segments',text);self.assertIn('(100 bp)',text);self.assertLess(len(text),350)
