"""Usable sequence navigation and compact annotation rows on generated DNA."""
import os,copy,unittest,random
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from unittest.mock import patch
from PySide6.QtWidgets import QApplication,QDialog,QDialogButtonBox,QLineEdit
from PySide6.QtCore import Qt,QPoint,QPointF,QCoreApplication,QEvent
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.primers import Primer
from ui.sequence_viewer import SequenceViewer

class SequenceWorkbenchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def viewer(self,source=None):
        v=SequenceViewer();v.resize(1000,620);v.set_sequence(source or Sequence(name='Generated review',seq='ACGT'*1500,topology='circular'));v.show();self.app.processEvents();self.addCleanup(self.dispose,v);return v,v.canvas()
    def dispose(self,v):v.close();v.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_default_uses_continuous_bases_full_width_ruler_and_hidden_find(self):
        v,c=self.viewer();self.assertFalse(c._group_bases);self.assertTrue(v._searchbar.isHidden());self.assertIsNone(c._fixed_width)
        self.assertEqual(c._ruler.width(),c.viewport().width());self.assertEqual(c.horizontalScrollBar().maximum(),0)
        for index in range(c._bases_per_line):
            point=QPoint(c._x_for_index(index)+1,c.line_geometry(0).top_offset+1)
            self.assertEqual(c._pos_at(point,clamp_caret=False),index)
    def test_grouping_changes_only_layout_and_preserves_selected_dna(self):
        v,c=self.viewer();v.select_range(17,123);before=copy.deepcopy(v.sequence.to_dict())
        for grouped in (True,False,True):
            v._act_grouped.setChecked(grouped);self.assertEqual(c._group_bases,grouped)
            self.assertEqual(c.selected_ranges(),[(17,123)]);self.assertEqual(v.sequence.to_dict(),before)
        self.assertGreater(c._x_for_index(10)-c._x_for_index(9),c._cw)
    def test_find_button_opens_and_escape_closes_search(self):
        v,c=self.viewer();v._find_button.click();self.app.processEvents();self.assertFalse(v._searchbar.isHidden())
        QTest.keyClick(v._find,Qt.Key_Escape);self.assertTrue(v._searchbar.isHidden())
    def test_coordinate_ruler_click_and_shift_click_select_bases(self):
        v,c=self.viewer();r=c._ruler;before=v.sequence.to_dict()
        QTest.mouseClick(r,Qt.LeftButton,pos=QPoint(c._x_for_index(10),5));self.assertEqual(c.caret(),10)
        QTest.mouseClick(r,Qt.LeftButton,Qt.ShiftModifier,QPoint(c._x_for_index(20),5));self.assertEqual(c.selected_ranges(),[(10,20)])
        self.assertFalse(c.is_edit_mode());self.assertEqual(v.sequence.to_dict(),before)
    def test_held_edge_drag_continues_without_additional_mouse_moves_and_stops(self):
        v,c=self.viewer();point=QPoint(c._x_for_index(4),c.line_geometry(0).top_offset+2)
        QTest.mousePress(c.viewport(),Qt.LeftButton,pos=point)
        edge=QPoint(c._x_for_index(12),c.viewport().height()-2)
        event=QMouseEvent(QEvent.MouseMove,QPointF(edge),Qt.NoButton,Qt.LeftButton,Qt.NoModifier);self.app.sendEvent(c.viewport(),event)
        before=c.verticalScrollBar().value();end=c.caret();QTest.qWait(500)
        self.assertGreater(c.verticalScrollBar().value(),before);self.assertGreater(c.caret(),end)
        QTest.mouseRelease(c.viewport(),Qt.LeftButton,pos=edge);self.assertFalse(c._edge_scroll.timer.isActive())
        stopped=c.verticalScrollBar().value();QTest.qWait(80);self.assertEqual(c.verticalScrollBar().value(),stopped)
    def test_replacing_source_cancels_held_selection(self):
        v,c=self.viewer();c._anchor=0;c._dragging=True;c._edge_scroll.track(QPoint(100,c.viewport().height()+30));self.assertTrue(c._edge_scroll.timer.isActive())
        v.set_sequence(Sequence(seq='A'*300));self.assertFalse(c._edge_scroll.timer.isActive());self.assertFalse(c._dragging)
    def test_select_range_supports_circular_origin_and_preserves_source(self):
        v,c=self.viewer(Sequence(seq='ACGT'*150,topology='circular'));before=v.sequence.to_dict()
        def enter(dialog):
            dialog.findChild(QLineEdit).setText('591–12');dialog.findChild(QDialogButtonBox).accepted.emit();self.assertEqual(dialog.result(),QDialog.Accepted);return QDialog.Accepted
        with patch.object(QDialog,'exec',enter):v.select_coordinates()
        self.assertEqual(c.selected_ranges(),[(590,600),(0,12)]);self.assertEqual(c.selected_text(),v.sequence.seq[590:]+v.sequence.seq[:12])
        self.assertIn('across origin',v._sel_label.text());self.assertEqual(v.sequence.to_dict(),before)
    def test_select_range_rejects_a_changed_source(self):
        v,c=self.viewer()
        def enter(dialog):
            dialog.findChild(QLineEdit).setText('5–12');v.set_sequence(Sequence(seq='C'*60));dialog.findChild(QDialogButtonBox).accepted.emit()
            self.assertEqual(dialog.result(),QDialog.Rejected);return QDialog.Rejected
        with patch.object(QDialog,'exec',enter):v.select_coordinates()
        self.assertEqual(c.selected_ranges(),[])
    def test_selection_status_shows_gc_and_has_space_to_read_it(self):
        v,c=self.viewer();v.select_range(0,100);self.app.processEvents()
        self.assertIn('50% GC',v._sel_label.text());self.assertIn('100 bp',v._sel_label.text());self.assertGreater(v._sel_label.width(),150)
    def test_grouping_and_search_preferences_round_trip_without_editing(self):
        from ui.main_window import _FileTab
        from ui.view_state import capture_display,restore_display
        tab=_FileTab();self.addCleanup(self.dispose,tab);v=tab.seq_viewer
        v._act_grouped.setChecked(True);v.focus_find();v._search_mode.setCurrentText('Annotations');data=capture_display(tab)
        v._act_grouped.setChecked(False);v._searchbar.hide();restore_display(tab,data)
        self.assertTrue(v.canvas()._group_bases);self.assertFalse(v._searchbar.isHidden());self.assertEqual(v._search_mode.currentText(),'Annotations')
        restore_display(tab,dict(version=1,group_bases=False));self.assertFalse(v.canvas()._group_bases)
    def test_perfect_primer_rows_are_compact_but_tails_keep_separate_space(self):
        rng=random.Random(739);dna=''.join(rng.choices('ACGT',k=600))
        exact=Sequence(seq=dna,primers=[Primer(name='Perfect',sequence=dna[20:40],start=20,end=40)])
        v,c=self.viewer(exact);c.set_line_width(60);self.app.processEvents();small=c.line_geometry(0).top_offset
        primer=c._display_primers[0];self.assertEqual(c.primer_levels(primer),1)
        tailed=Sequence(seq=dna,primers=[Primer(name='Tailed',sequence='TTAACCGG'+dna[20:40],start=20,end=40)])
        v.set_sequence(tailed);self.app.processEvents();primer=c._display_primers[0]
        self.assertEqual(c.primer_levels(primer),3);self.assertGreater(c.line_geometry(0).top_offset,small)
        for p,arrow,label,text in c._primer_geometry(0):
            self.assertGreaterEqual(label.top(),0)
            for rect,letters,state in c._primer_base_geometry(p,arrow,0):self.assertGreaterEqual(rect.top(),0)
    def test_find_and_goto_stay_inside_a_cloning_preview(self):
        from ui.main_window import MainWindow,NAV_CLONE
        from tests.test_window_view_shortcuts import Store
        with patch('ui.main_window.QSettings',return_value=Store()):w=MainWindow()
        self.addCleanup(self.dispose,w);w.core.set_sequence(Sequence(seq='ACGT'*300));w.core._set_dirty(False);w.show();w.activateWindow();tab=w.current_tab();tab.set_nav(NAV_CLONE)
        preview=tab.cloning_panel._gibson._workflow.previews[0];preview.views.setCurrentIndex(1);self.app.processEvents();c=preview.viewer.canvas();c.setFocus();self.app.processEvents()
        QTest.keyClick(c,Qt.Key_F,Qt.ControlModifier);self.app.processEvents()
        self.assertEqual(tab.nav_index(),NAV_CLONE);self.assertFalse(preview.viewer._searchbar.isHidden());self.assertTrue(preview.viewer._find.hasFocus())
        c.setFocus();QTest.keyClick(c,Qt.Key_G,Qt.ControlModifier);self.app.processEvents();self.assertTrue(preview.viewer._goto.hasFocus() or preview.viewer._goto.isAncestorOf(self.app.focusWidget()))
    def test_enzyme_labels_remain_above_compact_primer_rows_and_clickable(self):
        from restriction.digest import find_sites
        dna='AAAAGAATTCAAAA'+'ACGT'*150
        v,c=self.viewer(Sequence(seq=dna,topology='linear',primers=[Primer(name='Bound',sequence=dna[20:40],start=20,end=40)]))
        c.set_line_width(60);v.set_enzyme_sites(find_sites(dna,'EcoRI'))
        labels=list(c._enzyme_geometry(0));self.assertTrue(labels)
        primer_label=next(c._primer_geometry(0))[2]
        for kind,cut,detail,rect,text in labels:
            self.assertGreaterEqual(rect.top(),0);self.assertFalse(rect.intersects(primer_label))
            point=QPoint(round(rect.center().x()),round(rect.center().y()+c.line_view_y(0)))
            self.assertEqual(c._annotation_at(point)[0],'enzyme')
