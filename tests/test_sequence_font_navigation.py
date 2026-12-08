"""Font reflow is a display operation and zoom targets the visible view."""
import copy
import unittest
from PySide6.QtWidgets import QApplication,QMenu
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtCore import Qt,QPoint,QPointF
from PySide6.QtGui import QWheelEvent
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.view_state import validate_display
from ui.sequence_viewer import SequenceViewer
from ui.sequence_font_controls import fill_menu,resize,active_view,zoom_active


class SequenceFontTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def viewer(self):
        v=SequenceViewer();v.resize(1100,650)
        v.set_sequence(Sequence(name='Generated font review',seq='ACGT'*5000,
            features=[Feature(name='Generated coding region',start=10,end=1900,type='CDS')],
            primers=[Primer(name='Generated binding',sequence='ACGT'*5,start=100,end=120,strand=1)]))
        v.show();self.app.processEvents();self.addCleanup(self.dispose,v);return v,v.canvas()

    def test_reflow_keeps_selection_caret_source_and_translation_records(self):
        v,c=self.viewer();v.select_range(170,310)
        c.scroll_overview_to(6000);before=copy.deepcopy(v.sequence.to_dict())
        selected=v.get_selected_ranges();caret=v.caret();tracks=c._coding_tracks
        top=c.first_visible_line()*c._bases_per_line;old_width=c._bases_per_line
        for size in (24,8,16,12):
            c.set_font_size(size);self.app.processEvents()
            self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.caret(),caret)
            self.assertIs(c._coding_tracks,tracks);self.assertEqual(v.sequence.to_dict(),before)
            self.assertLessEqual(abs(c.first_visible_line()*c._bases_per_line-top),max(old_width,c._bases_per_line)*4)
            self.assertTrue(all(a<b for a,b in zip(c._line_offsets,c._line_offsets[1:])))

    def test_fixed_width_and_end_bounds_survive_larger_lettering(self):
        v,c=self.viewer();c.set_line_width(100);c.scroll_overview_to(len(v.sequence)-1)
        c.set_font_size(24);self.app.processEvents()
        self.assertEqual(c._bases_per_line,100);self.assertGreater(c.horizontalScrollBar().maximum(),0)
        self.assertLessEqual(c.verticalScrollBar().value(),c.verticalScrollBar().maximum())

    def test_menu_steps_bounds_and_invalid_values(self):
        v,c=self.viewer();menu=QMenu(v);fill_menu(menu,lambda:c)
        next(a for a in menu.actions() if a.text()=='Biggest').trigger();self.assertEqual(c._font.pointSize(),18)
        resize(c,1);self.assertEqual(c._font.pointSize(),20)
        c.set_font_size(24);resize(c,1);self.assertEqual(c._font.pointSize(),24)
        c.set_font_size(8);resize(c,-1);self.assertEqual(c._font.pointSize(),8)
        for bad in (True,7,25,12.5,'12'):
            with self.assertRaises(ValueError):c.set_font_size(bad)
            with self.assertRaises(ValueError):validate_display(dict(version=1,font_size=bad))

    def test_saved_font_size_and_legacy_default(self):
        from ui.main_window import _FileTab
        from ui.view_state import capture_display,restore_display
        tab=_FileTab();self.addCleanup(self.dispose,tab)
        tab.seq_viewer.canvas().set_font_size(18);state=capture_display(tab)
        self.assertEqual(state['font_size'],18)
        tab.seq_viewer.canvas().set_font_size(8);restore_display(tab,state)
        self.assertEqual(tab.seq_viewer.canvas()._font.pointSize(),18)
        state.pop('font_size');restore_display(tab,state)
        self.assertEqual(tab.seq_viewer.canvas()._font.pointSize(),12)

    def test_empty_sequence_can_reflow(self):
        v=SequenceViewer();self.addCleanup(self.dispose,v)
        v.canvas().set_font_size(24);v.canvas().set_font_size(8)
        self.assertEqual(v.canvas().verticalScrollBar().maximum(),0)

    def test_standalone_read_only_preview_accepts_font_shortcuts_without_a_main_window(self):
        from PySide6.QtTest import QTest
        v,c=self.viewer();v.select_range(10,40);selected=v.get_selected_ranges();before=copy.deepcopy(v.sequence.to_dict())
        c.setFocus();self.app.processEvents()
        QTest.keyClick(c,Qt.Key_Plus,Qt.ControlModifier);self.assertEqual(c._font.pointSize(),14)
        QTest.keyClick(c,Qt.Key_Minus,Qt.ControlModifier);self.assertEqual(c._font.pointSize(),12)
        c.set_font_size(18);QTest.keyClick(c,Qt.Key_0,Qt.ControlModifier);self.assertEqual(c._font.pointSize(),12)
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.sequence.to_dict(),before)

    def test_ctrl_wheel_accumulates_partial_steps_and_preserves_selection(self):
        v,c=self.viewer();v.select_range(30,80);selected=v.get_selected_ranges()
        def wheel(delta,mod):
            e=QWheelEvent(QPointF(100,100),QPointF(c.mapToGlobal(QPoint(100,100))),QPoint(),QPoint(0,delta),Qt.NoButton,mod,Qt.NoScrollPhase,False)
            QApplication.sendEvent(c.viewport(),e)
        wheel(60,Qt.ControlModifier);self.assertEqual(c._font.pointSize(),12)
        wheel(60,Qt.ControlModifier);self.assertEqual(c._font.pointSize(),14)
        self.assertEqual(v.get_selected_ranges(),selected)
        wheel(-120,Qt.NoModifier);self.assertGreater(c.verticalScrollBar().value(),0)
        self.assertEqual(c._font.pointSize(),14)

    def test_zoom_follows_visible_document_and_split_focus(self):
        from ui.main_window import _FileTab
        from PySide6.QtWidgets import QWidget,QVBoxLayout
        window=QWidget();tab=_FileTab();QVBoxLayout(window).addWidget(tab)
        tab.core.set_sequence(Sequence(name='Generated zoom routing',seq='ACGT'*500));tab.core._set_dirty(False)
        window.current_tab=lambda:tab;window.resize(1250,900);window.show()
        self.addCleanup(self.dispose,window);self.app.processEvents()
        tab.set_nav(1);tab.seq_viewer.canvas().setFocus();self.app.processEvents()
        self.assertIs(active_view(window),tab.seq_viewer.canvas())
        old_zoom=tab.map.canvas._zoom_target;zoom_active(window,1)
        self.assertEqual(tab.seq_viewer.canvas()._font.pointSize(),14)
        self.assertEqual(tab.map.canvas._zoom_target,old_zoom)
        tab.set_split_view(True);tab.map.canvas.setFocus();self.app.processEvents()
        self.assertIs(active_view(window),tab.map.canvas);zoom_active(window,1)
        self.assertGreater(tab.map.canvas._zoom_target,old_zoom)
        tab.set_split_view(False);tab.set_nav(3);tab.feature_panel.setFocus();self.app.processEvents()
        self.assertIsNone(active_view(window))

    def test_cloning_preview_font_choice_is_independent_of_document(self):
        from ui.cloning_preview import CloningPreview
        from PySide6.QtWidgets import QWidget,QVBoxLayout
        window=QWidget();preview=CloningPreview();QVBoxLayout(window).addWidget(preview)
        self.addCleanup(self.dispose,window);window.resize(1000,750);window.show()
        preview.map.set_sequence(Sequence(seq='ACGT'*500));preview.views.setCurrentIndex(1)
        self.app.processEvents();preview.viewer.canvas().setFocus();self.app.processEvents()
        self.assertIs(active_view(window),preview.viewer.canvas())
        zoom_active(window,1);self.assertEqual(preview.viewer.canvas()._font.pointSize(),14)
        preview.views.setCurrentIndex(0);preview.map.setFocus();self.app.processEvents()
        self.assertIs(active_view(window),preview.map)

    def test_large_translations_keep_separate_lanes_and_select_their_exact_triplet(self):
        from PySide6.QtTest import QTest
        v,c=self.viewer();v._set_translation_frames((1,2,3,-1,-2,-3));c.set_font_size(24);self.app.processEvents()
        cells=list(c._translation_geometry(0,c._bases_per_line))
        frame_cells=[cell for cell in cells if cell[0][0]=='frame']
        self.assertEqual({cell[0][1] for cell in frame_cells},{1,2,3,-1,-2,-3})
        first_by_frame={}
        for cell in frame_cells:first_by_frame.setdefault(cell[0],cell)
        rects=[cell[-1] for cell in first_by_frame.values()]
        for index,a in enumerate(rects):
            for b in rects[index+1:]:self.assertFalse(a.intersects(b))
        cell=next(cell for cell in frame_cells if cell[0]==('frame',-1))
        c.ensure_line_rect_visible(0,cell[-1]);self.app.processEvents()
        point=QPointF(cell[-1].center().x()-c.horizontalScrollBar().value(),cell[-1].center().y()+c.line_view_y(0)).toPoint()
        self.assertTrue(c.viewport().rect().contains(point));QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=point)
        selected=v.get_selected_ranges();self.assertEqual(sum(b-a for a,b in selected),3)
        expected=set(cell[3]);actual={position for a,b in selected for position in range(a,b)}
        self.assertEqual(actual,expected)
        protein=c._protein_selection;c.set_font_size(8)
        self.assertEqual(c._protein_selection,protein);self.assertEqual(v.get_selected_ranges(),selected)
