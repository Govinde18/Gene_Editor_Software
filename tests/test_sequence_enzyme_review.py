"""Searchable cut reviews preserve copy scope and coordinate guards."""
import os,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')


class EnzymeReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dialog(self,rows=None,current=None):
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        dialog=SequenceEnzymeReview(rows if rows is not None else [(1,'EcoRI (2)'),(10,'BamHI, EcoRI (11)'),(20,'BamHI (21)')],60,0,60,can_navigate=current)
        self.addCleanup(dialog.reject);self.addCleanup(dialog.deleteLater)
        return dialog
    def test_case_insensitive_name_and_coordinate_terms_filter_original_rows(self):
        d=self.dialog();d.filter.setText('  eCoRI  11 ')
        self.assertEqual(d.visible_rows(),[1]);self.assertEqual(d.table.currentRow(),1)
        self.assertEqual(d.count.text(),'1 of 3 cuts');self.assertTrue(d.go.isEnabled())
        d.filter.setText('before base 21');self.assertEqual(d.visible_rows(),[2])
        d.filter.clear();self.assertEqual(d.visible_rows(),[0,1,2])
    def test_next_previous_cycle_visible_rows_and_keep_open_does_not_close(self):
        d=self.dialog();d.filter.setText('EcoRI');d.keep_open.setChecked(True);requested=[];done=[]
        d.cut_requested.connect(requested.append);d.finished.connect(done.append)
        d.step(-1);self.assertEqual(d.table.currentRow(),1);d.navigate();self.assertEqual(requested,[10]);self.assertEqual(done,[])
        d.step(1);self.assertEqual(d.table.currentRow(),0);d.navigate();self.assertEqual(requested,[10,1]);self.assertIn('list remains open',d.status.text())
        d.keep_open.setChecked(False);d.navigate();self.assertEqual(done,[1])
    def test_no_matches_clear_navigation_and_selected_copy_but_copy_all_stays_complete(self):
        d=self.dialog();requested=[];d.cut_requested.connect(requested.append);d.filter.setText('absent')
        self.assertEqual(d.visible_rows(),[]);self.assertFalse(d.go.isEnabled());self.assertFalse(d.copy_selected.isEnabled());self.assertFalse(d.next.isEnabled())
        self.app.clipboard().setText('preserve');d.copy_selection();d.navigate();self.assertEqual(requested,[]);self.assertEqual(self.app.clipboard().text(),'preserve')
        d.copy_list();self.assertIn('EcoRI (2)',self.app.clipboard().text());self.assertIn('BamHI (21)',self.app.clipboard().text())
        self.assertIn('filter does not limit',self.app.clipboard().text());d.filter.clear();self.assertTrue(d.go.isEnabled())
    def test_selected_copy_only_contains_selected_group_and_explicit_status(self):
        d=self.dialog();d.filter.setText('21');d.copy_selection();text=self.app.clipboard().text()
        self.assertIn('Selected cut group',text);self.assertIn('BamHI (21)',text);self.assertNotIn('EcoRI',text)
        self.assertIn('Current source matches',text)
    def test_changed_or_deleted_source_blocks_repeat_navigation_and_keeps_evidence(self):
        state=[True];d=self.dialog(current=lambda:state[0]);d.keep_open.setChecked(True);requested=[];d.cut_requested.connect(requested.append);d.navigate();self.assertEqual(requested,[1])
        state[0]=False;d.step(1);d.navigate();self.assertEqual(requested,[1]);self.assertFalse(d.go.isEnabled())
        d.copy_selection();self.assertIn('Source changed',self.app.clipboard().text());self.assertIn('BamHI, EcoRI',self.app.clipboard().text())
        def deleted():raise RuntimeError('deleted source')
        d.can_navigate=deleted;d.copy_list();self.assertIn('unavailable',self.app.clipboard().text());d.navigate();self.assertEqual(requested,[1])
    def test_empty_list_has_clear_guidance_and_disabled_actions(self):
        d=self.dialog(rows=[]);self.assertEqual(d.count.text(),'0 of 0 cuts');self.assertIn('No displayed',d.status.text())
        self.assertFalse(d.go.isEnabled());self.assertFalse(d.copy_selected.isEnabled());self.assertFalse(d.copy_all.isEnabled())
    def test_menu_and_context_entry_open_current_line_without_overflow(self):
        from PySide6.QtWidgets import QMenu
        from PySide6.QtCore import QPointF
        from core.sequence import Sequence
        from restriction.digest import CutSite
        from ui.sequence_viewer import SequenceViewer
        from ui.sequence_display_controls import populate_enzyme_menu
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        viewer=SequenceViewer();viewer.set_sequence(Sequence(seq='ACGT'*30));c=viewer.canvas();c.set_line_width(60);c.set_enzyme_sites([CutSite('One',75,75,79,1)]);c.set_caret(75)
        self.addCleanup(viewer.close);menu=QMenu();self.addCleanup(menu.deleteLater);populate_enzyme_menu(viewer,menu)
        action=next(a for a in menu.actions() if a.text()=='Review Enzymes on Current Line…')
        captured=[]
        def inspect(dialog):captured.append(dialog.rows);dialog.reject();return 0
        with patch.object(SequenceEnzymeReview,'exec',new=inspect):action.trigger()
        self.assertEqual(captured,[[(75,'One (76)')]])
        geometry=next(c._enzyme_geometry(1));point=QPointF(geometry[3].center().x(),geometry[3].center().y()+c.line_view_y(1)).toPoint()
        context=c._context_menu(point);self.addCleanup(context.deleteLater)
        with patch.object(SequenceEnzymeReview,'exec',new=inspect):next(a for a in context.actions() if a.text()=='Review Enzymes on This Line…').trigger()
        self.assertEqual(len(captured),2)


if __name__=='__main__':unittest.main()
