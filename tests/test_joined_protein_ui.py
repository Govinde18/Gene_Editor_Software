"""Domain gaps are not selected/copied; single-residue selection still works."""
import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.protein import ProteinRecord,ProteinDocument


class JoinedProteinUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def workspace(self):
        from ui.protein_workspace import ProteinWorkspace
        record=ProteinRecord(name='joined fixture',sequence='MKLAVVAGHDEK',features=[dict(name='Joined domain',start=1,end=11,parts=[[1,4],[8,11]])])
        w=ProteinWorkspace(ProteinDocument(record));self.addCleanup(self.cleanup,w);return w
    def cleanup(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w._close_approved=True;w.close();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_domain_selection_copy_and_keyboard_preserve_exact_parts(self):
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest
        w=self.workspace();w.show();w.tabs.setCurrentWidget(w.feature_page);w.feature_page.show_sequence(0)
        self.assertEqual(w.sequence_view.selection_ranges(),[[1,4],[8,11]])
        self.assertEqual(w.sequence_view.selected_sequence(),'KLAHDE');self.assertIn('2 segments',w.selection_status.text())
        QTest.keyClick(w.sequence_view,Qt.Key_C,Qt.ControlModifier);self.assertEqual(self.app.clipboard().text(),'KLAHDE')
        self.assertEqual(len(w.sequence_view.extraSelections()),1)
    def test_single_residue_and_alignment_selection_clear_joined_highlights(self):
        from PySide6.QtGui import QTextCursor
        w=self.workspace();w.feature_page.select(0);cursor=w.sequence_view.textCursor();cursor.setPosition(5);cursor.setPosition(6,QTextCursor.KeepAnchor);w.sequence_view.setTextCursor(cursor)
        self.assertEqual(w.sequence_view.selection_ranges(),[[5,6]]);self.assertEqual(w.sequence_view.extraSelections(),[])
        w.feature_page.select(0);w._select_alignment_region(2,7);self.assertEqual(w.sequence_view.selection_ranges(),[[2,7]])
    def test_map_has_two_clickable_blocks_and_table_reports_join(self):
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest
        w=self.workspace();w.show();w.tabs.setCurrentWidget(w.feature_page);self.app.processEvents()
        self.assertEqual(len(w.feature_page.map.boxes),2);self.assertIn('join',w.feature_page.table.item(0,2).text())
        self.assertEqual(w.feature_page.map.boxes[0][1],w.feature_page.map.boxes[1][1])
        QTest.mouseClick(w.feature_page.map,Qt.LeftButton,pos=w.feature_page.map.boxes[1][0].center().toPoint());w.feature_page.copy_domain();self.assertEqual(self.app.clipboard().text(),'KLAHDE')
    def test_refresh_after_edit_clears_old_segment_selection(self):
        from dataclasses import replace
        w=self.workspace();w.feature_page.select(0);w.document.update(replace(w.document.record,sequence='MKK',features=[]));w.refresh()
        self.assertEqual(w.sequence_view.selection_ranges(),[]);self.assertEqual(w.sequence_view.extraSelections(),[])


if __name__=='__main__':unittest.main()
