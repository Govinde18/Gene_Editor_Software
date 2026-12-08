import unittest,copy
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QEvent,QPointF,QCoreApplication
from PySide6.QtGui import QMouseEvent
from core.sequence import Sequence
from ui.map_widget import MapCanvas

class MapDragTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def canvas(self):
        c=MapCanvas();c.resize(800,650);c.set_sequence(Sequence(seq='ACGT'*250,topology='circular'));c.show();self.app.processEvents()
        self.addCleanup(self.dispose,c);return c
    def dispose(self,c):
        c.close();c.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def point(self,c,bp):
        x,y,r=c._geometry();return c._polar(x,y,r,c._bp_to_angle(bp+.5,1000))
    def send(self,c,kind,point,button,buttons,mods=Qt.NoModifier):
        QApplication.sendEvent(c,QMouseEvent(kind,point,point,button,buttons,mods))
    def drag(self,c,start,end,mods=Qt.NoModifier):
        self.send(c,QEvent.MouseButtonPress,self.point(c,start),Qt.LeftButton,Qt.LeftButton,mods)
        self.send(c,QEvent.MouseMove,self.point(c,end),Qt.NoButton,Qt.LeftButton,mods)
        self.send(c,QEvent.MouseButtonRelease,self.point(c,end),Qt.LeftButton,Qt.NoButton,mods)
    def test_forward_reverse_and_origin_selection_preserve_dna_and_pan(self):
        for start,end,expected in ((100,250,[(100,250)]),(250,100,[(100,250)]),(950,50,[(950,1000),(0,50)]),(50,950,[(950,1000),(0,50)])):
            c=self.canvas();before=copy.deepcopy(c.sequence.to_dict());pan=QPointF(c._pan);events=[];c.selection_changed.connect(events.append)
            self.drag(c,start,end);self.assertEqual(events[-1],expected);self.assertEqual(c._pan,pan);self.assertEqual(c.sequence.to_dict(),before)
    def test_alt_drag_pans_instead_of_selecting(self):
        c=self.canvas();events=[];c.selection_changed.connect(events.append);self.drag(c,100,250,Qt.AltModifier)
        self.assertFalse(events);self.assertFalse(c._pan.isNull())
    def test_linear_drag_can_include_the_final_base(self):
        c=self.canvas();c.set_view_mode('linear');to_x,_,y=c._linear_geometry();events=[];c.selection_changed.connect(events.append)
        start=QPointF(to_x(100),y);end=QPointF(to_x(1000),y)
        self.send(c,QEvent.MouseButtonPress,start,Qt.LeftButton,Qt.LeftButton)
        self.send(c,QEvent.MouseMove,end,Qt.NoButton,Qt.LeftButton)
        self.send(c,QEvent.MouseButtonRelease,end,Qt.LeftButton,Qt.NoButton)
        self.assertEqual(events[-1],[(100,1000)])
    def test_full_turn_selects_the_whole_circle_and_emits_one_finished_range(self):
        c=self.canvas();finished=[];c.region_selected.connect(lambda a,b:finished.append((a,b)))
        self.send(c,QEvent.MouseButtonPress,self.point(c,0),Qt.LeftButton,Qt.LeftButton)
        for bp in (250,500,750,0):self.send(c,QEvent.MouseMove,self.point(c,bp),Qt.NoButton,Qt.LeftButton)
        self.send(c,QEvent.MouseButtonRelease,self.point(c,0),Qt.LeftButton,Qt.NoButton)
        self.assertEqual(finished,[(0,1000)])
    def test_changed_dna_cancels_the_gesture(self):
        c=self.canvas();events=[];c.region_selected.connect(lambda a,b:events.append((a,b)))
        self.send(c,QEvent.MouseButtonPress,self.point(c,100),Qt.LeftButton,Qt.LeftButton)
        c.sequence.seq='N'+c.sequence.seq[1:]
        self.send(c,QEvent.MouseMove,self.point(c,250),Qt.NoButton,Qt.LeftButton)
        self.send(c,QEvent.MouseButtonRelease,self.point(c,250),Qt.LeftButton,Qt.NoButton)
        self.assertFalse(events)
