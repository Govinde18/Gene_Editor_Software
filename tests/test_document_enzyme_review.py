"""Whole-DNA cut lookup uses lazy rows and preserves source coordinates."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt


class DocumentEnzymeReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dialog(self,rows=None,length=300,current=None):
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        d=SequenceEnzymeReview(rows or [(2,'EcoRI (3)'),(75,'BamHI (76)'),(200,'EcoRI (201)')],length,0,length,can_navigate=current,whole_document=True)
        self.addCleanup(d.reject);self.addCleanup(d.deleteLater);return d
    def test_filter_far_cut_and_copy_use_original_coordinate_not_visible_row(self):
        d=self.dialog();d.filter.setText('EcoRI 201');self.assertEqual(d.visible_rows(),[2])
        self.assertEqual(d.model.rowCount(),1);self.assertEqual(d.model.data(d.model.index(0,0)),'before base 201')
        requested=[];d.cut_requested.connect(requested.append);d.keep_open.setChecked(True);d.navigate();self.assertEqual(requested,[200])
        d.copy_selection();text=self.app.clipboard().text();self.assertIn('EcoRI (201)',text);self.assertNotIn('BamHI',text)
        d.copy_list();self.assertIn('BamHI (76)',self.app.clipboard().text());self.assertIn('Entire DNA',d.windowTitle())
    def test_next_previous_filter_wrap_and_clear_restore_selection(self):
        d=self.dialog();d.filter.setText('EcoRI');self.assertEqual(d.selected_row(),0)
        d.step(-1);self.assertEqual(d.selected_row(),2);d.filter.clear();self.assertEqual(d.selected_row(),2)
        d.step(1);self.assertEqual(d.selected_row(),0)
        d.filter.setText('missing');self.assertFalse(d.go.isEnabled());self.assertFalse(d.copy_selected.isEnabled());self.assertEqual(d.model.rowCount(),0)
        d.filter.clear();self.assertEqual(d.selected_row(),0);self.assertTrue(d.go.isEnabled())
    def test_twenty_thousand_groups_search_and_last_row_remain_lazy(self):
        from PySide6.QtWidgets import QTableView,QTableWidget
        d=self.dialog([(i,f'Enzyme{i} ({i+1:,})') for i in range(20000)],length=20000)
        self.assertIsInstance(d.table,QTableView);self.assertNotIsInstance(d.table,QTableWidget)
        self.assertEqual(d.model.rowCount(),20000);d.filter.setText('Enzyme19999');self.assertEqual(d.selected_row(),19999)
        self.assertEqual(d.model.data(d.model.index(0,0)),'before base 20,000')
        selected=[];d.cut_requested.connect(selected.append);d.navigate();self.assertEqual(selected,[19999])
    def test_model_rejects_invalid_or_oversized_snapshots_and_preserves_full_names(self):
        from ui.enzyme_cut_model import EnzymeCutModel
        for rows,length in [([(True,'bad')],10),([(11,'bad')],10),([(1,'a'),(1,'b')],10),([(2,'a'),(1,'b')],10),([],0),([(0,'a')]*200001,300000),([(0,'x'*20000001)],10)]:
            with self.assertRaises(ValueError):EnzymeCutModel(rows,length)
        m=EnzymeCutModel([(0,'<Alias&Name> (1)'),(10,'End (after 10)')],10)
        self.assertEqual(m.data(m.index(1,0)),'after base 10');self.assertEqual(m.data(m.index(0,1)),'<Alias&Name>')
        self.assertIn('&lt;Alias&amp;Name&gt;',m.data(m.index(0,1),Qt.ToolTipRole))
    def test_changed_source_blocks_navigation_but_retains_snapshot_copy(self):
        state=[True];d=self.dialog(current=lambda:state[0]);d.keep_open.setChecked(True);requested=[];d.cut_requested.connect(requested.append)
        d.filter.setText('201');state[0]=False;d.navigate();self.assertEqual(requested,[]);self.assertFalse(d.go.isEnabled())
        d.copy_selection();self.assertIn('Source changed',self.app.clipboard().text());self.assertIn('EcoRI (201)',self.app.clipboard().text())
    def test_entire_dna_menu_review_opens_sequence_from_map_without_editing(self):
        from ui.main_window import MainWindow,NAV_MAP,NAV_SEQ
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        from core.sequence import Sequence
        from restriction.digest import CutSite
        from PySide6.QtCore import QCoreApplication,QEvent
        w=MainWindow();w.core.set_sequence(Sequence(seq='ACGT'*60,topology='circular'));w.core._set_dirty(False)
        tab=w.current_tab();tab.seq_viewer.set_enzyme_sites([CutSite('EcoRI',2,2,6,1),CutSite('BamHI',75,75,79,1),CutSite('EcoRI',200,200,204,1)])
        before=copy.deepcopy(w.core.sequence.to_dict());tab.set_nav(NAV_MAP)
        def inspect(d):
            self.assertTrue(d.whole_document);self.assertEqual(d.source_info['name'],w.core.sequence.name);self.assertEqual(len(d.source_info['sha256']),64);self.assertEqual(len(d.rows),3);d.filter.setText('201');d.navigate();return 0
        try:
            with patch.object(SequenceEnzymeReview,'exec',new=inspect):next(a for a in w._enzymes_menu.actions() if a.text()=='Review Enzymes in Entire DNA…').trigger()
            self.assertEqual(tab.nav_index(),NAV_SEQ);self.assertEqual(tab.seq_viewer.caret(),200);self.assertEqual(w.core.sequence.to_dict(),before);self.assertFalse(w.core.dirty)
        finally:w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_sequence_enzyme_search_refreshes_immediately_when_sites_change(self):
        from ui.sequence_viewer import SequenceViewer
        from core.sequence import Sequence
        from restriction.digest import CutSite
        v=SequenceViewer();v.set_sequence(Sequence(seq='ACGT'*60));self.addCleanup(v.close)
        v._search_mode.setCurrentText('Enzymes');v._find.setText('EcoRI')
        v.set_enzyme_sites([CutSite('EcoRI',10,11,15,1,'GAATTC')]);self.assertEqual(len(v._search_results),1)
        v.set_enzyme_sites([]);self.assertEqual(v._search_results,[])
        v.set_enzyme_sites([CutSite('EcoRI',75,76,80,1,'GAATTC')]);self.assertEqual(v._search_results[0][2],[(75,81)])


if __name__=='__main__':unittest.main()
