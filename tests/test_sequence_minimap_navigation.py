"""Overview navigation retains DNA state and paints actual annotation segments."""
import copy
import unittest
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPoint,QPointF,QEvent,QCoreApplication
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.sequence_viewer import SequenceViewer
from ui import theme


class MinimapNavigationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def viewer(self,sequence=None):
        v=SequenceViewer();v.resize(1100,570)
        v.set_sequence(sequence or Sequence(name='Generated overview',seq='ACGT'*4000))
        v.show();self.app.processEvents();self.addCleanup(self.dispose,v);return v,v.canvas(),v._minimap

    def dispose(self,v):
        v.close();v.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def move(self,m,point):
        event=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(m.mapToGlobal(point)),Qt.NoButton,Qt.LeftButton,Qt.NoModifier)
        QApplication.sendEvent(m,event);self.app.processEvents()

    def test_click_retains_established_exact_caret_navigation(self):
        v,c,m=self.viewer();QTest.mouseClick(m,Qt.LeftButton,pos=QPoint(m.width()//2,15))
        self.assertAlmostEqual(v.caret(),len(v.sequence)//2,delta=1)

    def test_hover_preview_is_exact_bounded_and_escapes_annotation_names(self):
        seq=Sequence(seq='ACGT'*40,features=[Feature(name='<b>Joined & marker</b>',start=0,end=150,parts=[[0,10],[140,150]])],primers=[
            Primer(name='<primer>',sequence='ACGT'*5,start=0,end=20,strand=1)])
        v,c,m=self.viewer(seq);selected=v.get_selected_ranges();caret=v.caret();before=copy.deepcopy(seq.to_dict())
        first=m._preview_text(5);gap=m._preview_text(70);last=m._preview_text(159)
        self.assertIn('Base 6',first);self.assertIn('1–60',first)
        self.assertIn('&lt;b&gt;Joined &amp; marker&lt;/b&gt;',first);self.assertIn('&lt;primer&gt;',first)
        self.assertNotIn('Joined',gap);self.assertIn('121–160',last)
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.caret(),caret);self.assertEqual(seq.to_dict(),before)

    def test_preview_display_choice_round_trips_and_respects_annotation_visibility(self):
        v,c,m=self.viewer(Sequence(seq='ACGT'*40,features=[Feature(name='Visible region',start=0,end=80)]))
        v._act_feat.setChecked(False);self.assertNotIn('Visible region',m._preview_text(5))
        v._act_minimap_preview.setChecked(False);self.assertFalse(m._preview_enabled)
        v._act_minimap_preview.setChecked(True);self.assertTrue(m._preview_enabled)
        from ui.main_window import _FileTab
        from ui.view_state import capture_display,restore_display
        tab=_FileTab();self.addCleanup(self.dispose,tab);tab.seq_viewer._act_minimap_preview.setChecked(False)
        data=capture_display(tab);self.assertIs(data['flags']['minimap_preview'],False)
        tab.seq_viewer._act_minimap_preview.setChecked(True);restore_display(tab,data)
        self.assertFalse(tab.seq_viewer._minimap._preview_enabled)

    def test_dragging_viewport_moves_scroll_without_changing_selected_dna_or_source(self):
        v,c,m=self.viewer();v.select_range(400,460);before=copy.deepcopy(v.sequence.to_dict())
        selected=v.get_selected_ranges();caret=v.caret();start=m._viewport_rect().center().toPoint();end=QPoint(m.width()*3//4,15)
        QTest.mousePress(m,Qt.LeftButton,pos=start);self.move(m,end);QTest.mouseRelease(m,Qt.LeftButton,pos=end)
        self.assertGreater(c.verticalScrollBar().value(),0)
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.caret(),caret)
        self.assertEqual(v.sequence.to_dict(),before)

    def test_keyboard_browsing_reaches_both_ends_without_moving_the_caret(self):
        v,c,m=self.viewer();v.select_range(100,150);selected=v.get_selected_ranges();caret=v.caret();m.setFocus()
        QTest.keyClick(m,Qt.Key_End);self.assertEqual(c.verticalScrollBar().value(),c.verticalScrollBar().maximum())
        QTest.keyClick(m,Qt.Key_Home);self.assertEqual(c.verticalScrollBar().value(),0)
        QTest.keyClick(m,Qt.Key_PageDown);self.assertGreater(c.verticalScrollBar().value(),0)
        self.assertEqual(v.get_selected_ranges(),selected);self.assertEqual(v.caret(),caret)

    def test_scroll_uses_actual_variable_height_blocks(self):
        primers=[Primer(name=f'Generated crowded primer {i}',sequence='ACGT'*5,start=475,end=495,strand=-1) for i in range(12)]
        v,c,m=self.viewer(Sequence(seq='ACGT'*4000,primers=primers))
        heights=[b-a for a,b in zip(c._line_offsets,c._line_offsets[1:])]
        self.assertGreater(len(set(heights)),1)
        c.scroll_overview_to(4500);line=4500//c._bases_per_line
        self.assertEqual(c.verticalScrollBar().value(),c._line_offsets[line])

    def test_origin_and_joined_feature_segments_do_not_fill_unrelated_dna(self):
        seq=Sequence(seq='ACGT'*250,topology='circular',features=[
            Feature(name='Origin marker',start=900,end=100,color='#11aa55'),
            Feature(name='Joined marker',start=200,end=750,parts=[[200,250],[700,750]],color='#dd7711')])
        _,c,m=self.viewer(seq);image=m.grab().toImage();scale=image.width()/m.width()
        color=lambda base: image.pixelColor(round(m._x(base)*scale),round(9*scale)).name()
        self.assertEqual(color(950),'#11aa55');self.assertEqual(color(50),'#11aa55')
        self.assertEqual(color(220),'#dd7711');self.assertNotEqual(color(400),'#dd7711')
        c.set_options(features=False);image=m.grab().toImage()
        self.assertNotEqual(image.pixelColor(round(m._x(950)*scale),round(9*scale)).name(),'#11aa55')

    def test_reverse_features_and_wrap_primers_use_their_own_lanes(self):
        seq=Sequence(seq='ACGT'*250,topology='circular',features=[Feature(name='Reverse',start=200,end=300,strand=-1,color='#7799dd')],
            primers=[Primer(name='Wrap primer',sequence='ACGT'*5,start=990,end=1010,color='#ee3311')])
        _,_,m=self.viewer(seq);image=m.grab().toImage();scale=image.width()/m.width()
        pixel=lambda base,y:image.pixelColor(round(m._x(base)*scale),round(y*scale)).name()
        # The viewport border can cross one base as wrapping/toolbar height changes.
        self.assertTrue(any(pixel(base,21)=='#7799dd' for base in range(220,281,5)))
        self.assertEqual(pixel(995,3),'#ee3311');self.assertEqual(pixel(5,3),'#ee3311')

    def test_source_replacement_cancels_the_old_drag_instead_of_moving_new_dna(self):
        v,c,m=self.viewer();start=QPoint(m.width()//4,15);QTest.mousePress(m,Qt.LeftButton,pos=start)
        v.set_sequence(Sequence(name='New generated document',seq='ACGT'*500));caret=v.caret()
        self.move(m,QPoint(m.width()*3//4,15));QTest.mouseRelease(m,Qt.LeftButton,pos=QPoint(m.width()*3//4,15))
        self.assertEqual(v.caret(),caret);self.assertIsNone(m._press_point)

    def test_empty_and_single_base_documents_have_safe_bounded_navigation(self):
        for dna in ('','A'):
            v,c,m=self.viewer(Sequence(seq=dna));QTest.mouseClick(m,Qt.LeftButton,pos=QPoint(0,15));QTest.keyClick(m,Qt.Key_End)
            self.assertLessEqual(v.caret(),len(dna));self.assertGreaterEqual(c.verticalScrollBar().value(),0)
