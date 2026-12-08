"""Ordered oligo copying is independent of strand, sorting and DNA selections."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QWidget,QVBoxLayout
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtGui import QAction,QKeySequence
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from ui.cloning_preview import CloningPreview

def source():
    dna='ACGTTGCAAGTCCTGA'*8
    return Sequence(seq=dna,topology='linear',primers=[Primer(name='Same name',sequence='GGATCC'+dna[5:21],start=5,end=21),Primer(name='Same name',sequence='CCGG'+reverse_complement(dna[40:56]),start=40,end=56,strand=-1),Primer(name='Unbound',sequence='TTAACCGGTTAA')])

class CloningPrimerCopyTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def preview(self,parent=None):
        s=source();p=CloningPreview(parent,coordinate_input=False);p.resize(1050,650);p.map.set_sequence(s);p.sync_source();p.views.setCurrentIndex(3);p.show();self.app.processEvents();self.addCleanup(self.cleanup,p);return p,s
    def select(self,p,index):
        row=next(row for row in range(p.primers.rowCount()) if p.primers.item(row,0).data(Qt.UserRole)==index);p.primers.selectRow(row);return row
    def test_button_copies_exact_reverse_ordered_oligo_with_tail_and_no_source_edits(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());self.select(p,1);self.assertTrue(p.copy_primer_button.isEnabled());QTest.mouseClick(p.copy_primer_button,Qt.LeftButton);self.assertEqual(self.app.clipboard().text(),s.primers[1].sequence);self.assertEqual(s.to_dict(),before)
    def test_sort_filter_and_duplicate_names_keep_original_record_identity(self):
        p,s=self.preview();p.primers.sortItems(2,Qt.DescendingOrder);p.primer_filter.setText('CCGG');self.select(p,1);p._copy_primer_row();self.assertEqual(self.app.clipboard().text(),s.primers[1].sequence)
        p.primer_filter.setText('absent');self.assertFalse(p.copy_primer_button.isEnabled());self.app.clipboard().setText('sentinel');p._copy_primer_row();self.assertEqual(self.app.clipboard().text(),'sentinel')
    def test_control_c_is_claimed_by_table_instead_of_parent_dna_copy(self):
        parent=QWidget();self.addCleanup(self.cleanup,parent);layout=QVBoxLayout(parent);p,s=self.preview(parent);layout.addWidget(p);parent.show();seen=[];action=QAction(parent);action.setShortcut(QKeySequence.Copy);action.triggered.connect(lambda:seen.append(True));parent.addAction(action);self.app.processEvents();self.select(p,1);p.primers.setFocus();QTest.keyClick(p.primers,Qt.Key_C,Qt.ControlModifier);self.assertEqual(self.app.clipboard().text(),s.primers[1].sequence);self.assertEqual(seen,[])
    def test_filter_edit_control_c_keeps_normal_text_copy(self):
        p,s=self.preview();self.select(p,0);p.primer_filter.setText('Same');p.primer_filter.selectAll();p.primer_filter.setFocus();QTest.keyClick(p.primer_filter,Qt.Key_C,Qt.ControlModifier);self.assertEqual(self.app.clipboard().text(),'Same')
    def test_stale_source_blocks_copy_clears_selection_and_requires_reselection(self):
        p,s=self.preview();self.select(p,1);self.app.clipboard().setText('sentinel');s.primers[1].sequence='AAAA'+s.primers[1].sequence;p._copy_primer_row();self.assertEqual(self.app.clipboard().text(),'sentinel');self.assertFalse(p.copy_primer_button.isEnabled());self.assertIn('Source changed',p.notice.text());self.select(p,1);p._copy_primer_row();self.assertEqual(self.app.clipboard().text(),s.primers[1].sequence)
    def test_unbound_record_copies_without_a_binding_prediction_or_map_navigation(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());selection=p.map._selection;self.select(p,2);p._copy_primer_row();self.assertEqual(self.app.clipboard().text(),s.primers[2].sequence);self.assertEqual(p.map._selection,selection);self.assertEqual(s.to_dict(),before)
    def test_no_row_and_empty_source_do_not_clear_clipboard(self):
        p,s=self.preview();self.app.clipboard().setText('sentinel');p.primers.clearSelection();self.assertFalse(p.copy_primer_button.isEnabled());QTest.keyClick(p.primers,Qt.Key_C,Qt.ControlModifier);self.assertEqual(self.app.clipboard().text(),'sentinel');p.map.set_sequence(None);p.sync_source();self.assertFalse(p.copy_primer_button.isEnabled());self.assertEqual(p.primers.rowCount(),0)

if __name__=='__main__':unittest.main()
