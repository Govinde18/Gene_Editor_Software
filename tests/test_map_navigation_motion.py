"""Map navigation is stable under rapid wheel input and interrupted feedback."""
import copy
import math
import unittest
from PySide6.QtCore import Qt,QPoint,QPointF,QCoreApplication,QEvent,QAbstractAnimation
from PySide6.QtGui import QWheelEvent,QMouseEvent
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence
from ui.map_widget import MapCanvas
from ui import motion


class MapNavigationMotionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def setUp(self):
        old=motion.reduced();self.addCleanup(motion.set_reduced,old);motion.set_reduced(False)

    def canvas(self,circular=True):
        c=MapCanvas();c.resize(800,650);c.set_sequence(Sequence(seq='ACGT'*1500,topology='circular' if circular else 'linear'))
        c.show();self.app.processEvents();self.addCleanup(self.dispose,c);return c

    def dispose(self,c):
        c.close();c.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def wheel(self,c,point,angle=120,pixels=0,horizontal=0):
        event=QWheelEvent(point,QPointF(c.mapToGlobal(point.toPoint())),QPoint(0,pixels),QPoint(horizontal,angle),Qt.NoButton,Qt.NoModifier,Qt.NoScrollPhase,False)
        QApplication.sendEvent(c,event);return event

    def test_circular_wheel_keeps_the_same_dna_point_under_the_pointer(self):
        c=self.canvas();c._pan=QPointF(35,-20);c._rotation=33
        x,y,r=c._geometry();point=c._polar(x,y,r,c._bp_to_angle(850,len(c.sequence)))
        motion.set_reduced(True);self.wheel(c,point)
        x,y,r=c._geometry();after=c._polar(x,y,r,c._bp_to_angle(850,len(c.sequence)))
        self.assertLess(math.hypot(after.x()-point.x(),after.y()-point.y()),.001)

    def test_focused_standalone_map_accepts_zoom_keys_without_editing_dna(self):
        c=self.canvas();motion.set_reduced(True);before=copy.deepcopy(c.sequence.to_dict())
        c.setFocus();self.app.processEvents();QTest.keyClick(c,Qt.Key_Plus,Qt.ControlModifier)
        self.assertAlmostEqual(c._zoom,1.15)
        QTest.keyClick(c,Qt.Key_Minus,Qt.ControlModifier);self.assertAlmostEqual(c._zoom,1)
        self.assertEqual(c.sequence.to_dict(),before)

    def test_linear_wheel_preserves_the_point_and_backbone_height(self):
        c=self.canvas(False);c._pan=QPointF(-40,17);to_x,_,y=c._linear_geometry();point=QPointF(to_x(2500),y)
        motion.set_reduced(True);self.wheel(c,point)
        to_x,_,after_y=c._linear_geometry();self.assertAlmostEqual(to_x(2500),point.x());self.assertEqual(after_y,y)

    def test_partial_and_pixel_wheels_are_proportional_and_horizontal_events_do_not_zoom(self):
        c=self.canvas();point=QPointF(250,280);motion.set_reduced(True)
        self.wheel(c,point,angle=30);self.assertAlmostEqual(c._zoom_target,1.12**.25)
        self.wheel(c,point,angle=0,pixels=25);self.assertAlmostEqual(c._zoom_target,1.12**.5)
        previous=c._zoom_target
        self.wheel(c,point,angle=0,horizontal=120);self.wheel(c,point,angle=0)
        self.assertEqual(c._zoom_target,previous)

    def test_rapid_retargeting_finishes_without_changing_source_or_selection(self):
        c=self.canvas();c.set_selection(10,80);before=copy.deepcopy(c.sequence.to_dict());point=QPointF(180,250)
        for _ in range(8):self.wheel(c,point)
        QTest.qWait(190)
        self.assertAlmostEqual(c._zoom,1.12**8,places=4);self.assertIsNone(c._zoom_anchor)
        self.assertEqual(c._selection,(10,80));self.assertEqual(c.sequence.to_dict(),before)

    def test_reducing_motion_mid_zoom_reaches_the_same_anchored_target(self):
        c=self.canvas();point=QPointF(160,200)
        self.wheel(c,point);motion.set_reduced(True)
        self.assertAlmostEqual(c._zoom,1.12);self.assertIsNone(c._zoom_anchor)
        self.assertAlmostEqual(c._pan.x(),(point.x()-c.width()/2)*(1-1.12))

    def test_starting_a_pan_stops_zoom_from_overwriting_the_drag(self):
        c=self.canvas();self.wheel(c,QPointF(160,250));QTest.qWait(40)
        QTest.mousePress(c,Qt.LeftButton,pos=QPoint(300,250));frozen=c._zoom
        self.assertEqual(c._zoom_animation.state(),QAbstractAnimation.State.Stopped)
        QTest.qWait(160);self.assertEqual(c._zoom,frozen)
        QTest.mouseRelease(c,Qt.LeftButton,pos=QPoint(300,250))

    def test_new_navigation_hint_outlives_the_old_hint_deadline(self):
        c=self.canvas();c.flash(20);QTest.qWait(400);c.flash(90);QTest.qWait(350)
        self.assertEqual(c._flash_pos,90);self.assertGreater(c._flash_alpha,0)
        QTest.qWait(400);self.assertIsNone(c._flash_pos)

    def test_loading_a_new_source_and_reducing_motion_clear_old_hints(self):
        c=self.canvas();c.flash(500);c.set_sequence(Sequence(seq='ACGT'*20))
        self.assertIsNone(c._flash_pos)
        c.flash(10);motion.set_reduced(True);self.assertIsNone(c._flash_pos)
        c.flash(20);self.assertIsNone(c._flash_pos)

    def test_invalid_zoom_requests_and_bounds_remain_finite(self):
        c=self.canvas()
        for value in (float('nan'),float('inf'),-1,0):c.zoom(value)
        self.assertEqual(c._zoom_target,1.)
        motion.set_reduced(True);c.zoom(1e100);self.assertEqual(c._zoom,6.)
        c.zoom(1e-100);self.assertEqual(c._zoom,.3)
