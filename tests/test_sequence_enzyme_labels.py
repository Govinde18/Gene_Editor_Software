"""Bounded sequence enzyme lanes, complete overflow lists and strand cut hits."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import QPointF,Qt,QEvent
from PySide6.QtGui import QFontMetrics,QMouseEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from restriction.digest import CutSite


class SequenceEnzymeLabels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def viewer(self,sequence=None):
        from ui.sequence_viewer import SequenceViewer
        v=SequenceViewer();v.resize(1050,800);v.set_sequence(sequence or Sequence(name='Generated enzyme rows',seq='ACGT'*90,topology='circular'));v.show()
        v.canvas().set_line_width(60);self.app.processEvents();self.addCleanup(v.close);return v,v.canvas()
    def point(self,c,rect,line=0):
        return QPointF(rect.center().x()-c.horizontalScrollBar().value(),rect.center().y()+c.line_view_y(line)).toPoint()
    def test_dense_lanes_use_font_height_stay_in_bounds_and_report_overflow(self):
        v,c=self.viewer();c.set_enzyme_sites([CutSite('Long name '+str(i),i,i,i+4,1) for i in range(55)])
        rects=[g[3] for g in c._enzyme_geometry(0) if g[0]=='enzyme']
        self.assertGreater(len(c._enzyme_label_overflow[0]),0)
        self.assertLessEqual(max(row for labels in c._enzyme_label_layout.values() for _,_,row in labels),5)
        self.assertGreaterEqual(c._enzyme_row_step,QFontMetrics(c._label_font).height()+3)
        for i,rect in enumerate(rects):
            self.assertGreaterEqual(rect.top(),0);self.assertGreaterEqual(rect.left(),c._left)
            self.assertLessEqual(rect.right(),c._x_for_index(60)+c._cw)
            self.assertFalse(any(rect.intersects(other) for other in rects[i+1:]))
        self.assertEqual(sum(len(items) for items in c._enzyme_marks_by_line.values()),110)
    def test_last_column_long_aliases_are_elided_but_coordinates_and_hover_survive(self):
        v,c=self.viewer();name='<Custom&Alias>'+('name '*100)
        c.set_enzyme_sites([CutSite(name,59,59,59,1)]);kind,cut,full,rect,text=next(c._enzyme_geometry(0))
        self.assertIn('…',text);self.assertTrue(text.endswith('(60)'));self.assertIn(name,full)
        self.assertEqual(c._annotation_at(self.point(c,rect))[:2],('enzyme',59))
        point=self.point(c,rect)
        event=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(c.viewport().mapToGlobal(point)),Qt.NoButton,Qt.NoButton,Qt.NoModifier)
        self.app.sendEvent(c.viewport(),event)
        self.assertIn('&lt;Custom&amp;Alias&gt;',c.viewport().toolTip())
        QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=self.point(c,rect));self.assertEqual(c.caret(),59)
    def test_label_navigation_and_context_copy_never_edit_dna(self):
        v,c=self.viewer();c.set_enzyme_sites([CutSite('Alpha',10,10,14,1),CutSite('Beta',10,10,14,1)])
        before=copy.deepcopy(c.sequence.to_dict());rect=next(c._enzyme_geometry(0))[3];point=self.point(c,rect)
        QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=point);self.assertEqual(c.caret(),10)
        menu=c._context_menu(point);self.addCleanup(menu.deleteLater)
        next(a for a in menu.actions() if a.text()=='Copy Enzyme Names and Cut').trigger()
        self.assertEqual(self.app.clipboard().text(),'Alpha, Beta (11)');self.assertEqual(c.sequence.to_dict(),before)
    def test_overflow_list_contains_every_group_and_navigates_to_selected_cut(self):
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        v,c=self.viewer();c.set_enzyme_sites([CutSite('Enzyme '+str(i),i,i,i+4,1) for i in range(55)])
        before=copy.deepcopy(c.sequence.to_dict())
        def inspect(dialog):
            self.assertEqual(dialog.table.rowCount(),55);dialog.table.selectRow(45);dialog.copy_list()
            self.assertIn('Enzyme 54 (55)',self.app.clipboard().text());dialog.navigate();return 0
        with patch.object(SequenceEnzymeReview,'exec',new=inspect):
            badge=next(g for g in c._enzyme_geometry(0) if g[0]=='enzyme_overflow')
            QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=self.point(c,badge[3]))
        self.assertEqual(c.caret(),45);self.assertEqual(c.sequence.to_dict(),before)
    def test_changed_source_blocks_opened_list_navigation_but_retains_copy(self):
        from ui.sequence_enzyme_review import SequenceEnzymeReview
        v,c=self.viewer();c.set_enzyme_sites([CutSite('E'+str(i),i,i,i+4,1) for i in range(55)])
        def inspect(dialog):
            c.sequence.seq='N'+c.sequence.seq[1:];dialog.navigate();self.assertFalse(dialog.go.isEnabled())
            self.assertIn('changed',dialog.status.text());dialog.copy_list();self.assertIn('Source changed',self.app.clipboard().text());return 0
        with patch.object(SequenceEnzymeReview,'exec',new=inspect):c._show_enzyme_overflow(0)
        self.assertEqual(c.caret(),0)
    def test_staggered_cut_across_line_boundary_preserves_both_strands(self):
        v,c=self.viewer();c.set_enzyme_sites([CutSite('Boundary',55,58,62,1)])
        self.assertEqual([(cut,strand) for cut,strand,_ in c._enzyme_marks_by_line[0]],[(58,1)])
        self.assertEqual([(cut,strand) for cut,strand,_ in c._enzyme_marks_by_line[1]],[(62,-1)])
        local=QPointF(c._x_for_index(2),c.line_geometry(1).top_offset+c._ch+3)
        hit=c._annotation_at(QPointF(local.x(),local.y()+c.line_view_y(1)));self.assertEqual(hit[:2],('enzyme',62));self.assertIn('bottom-strand',hit[2])
        c.set_options(complement=False);self.assertNotEqual(c._annotation_at(QPointF(local.x(),local.y()+c.line_view_y(1))),hit)
    def test_linear_terminal_cut_and_circular_origin_markers_are_not_dropped(self):
        v,c=self.viewer(Sequence(seq='ACGT'*15,topology='linear'));c.set_enzyme_sites([CutSite('End',55,60,60,1)])
        label=next(c._enzyme_geometry(0));self.assertIn('after 60',label[2]);self.assertEqual(len(c._enzyme_marks_by_line[0]),2)
        QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=self.point(c,label[3]));self.assertEqual(c.caret(),60)
        c.set_sequence(Sequence(seq='ACGT'*30,topology='circular'));c.set_enzyme_sites([CutSite('Origin',115,118,2,1)])
        self.assertEqual(c._enzyme_marks_by_line[0][0][:2],(2,-1));self.assertEqual(c._enzyme_marks_by_line[1][0][:2],(118,1))
    def test_rewrap_hide_and_source_replacement_clear_old_label_layout(self):
        v,c=self.viewer();c.set_enzyme_sites([CutSite('One',75,75,79,1)]);self.assertIn(1,c._enzyme_label_layout)
        c.set_line_width(100);self.assertIn(0,c._enzyme_label_layout);self.assertNotIn(1,c._enzyme_label_layout)
        c.set_options(enzymes=False);self.assertEqual(list(c._enzyme_geometry(0)),[])
        c.set_sequence(None);self.assertEqual(c._enzyme_label_layout,{});self.assertEqual(c._enzyme_marks_by_line,{})


if __name__=='__main__':unittest.main()
