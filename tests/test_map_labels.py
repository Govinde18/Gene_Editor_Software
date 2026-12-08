"""Dense enzyme maps retain cut markers while keeping labels off DNA tracks."""
import os,copy,math,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QPointF,QRectF
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from restriction.digest import CutSite


class MapLabelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def canvas(self,width=900,height=650):
        from ui.map_widget import MapCanvas
        c=MapCanvas();c.resize(width,height)
        c.set_sequence(Sequence(name='Synthetic dense map',seq='ACGT'*250,topology='circular',features=[Feature(name='Feature at the pole',start=0,end=120)]))
        c.show();self.addCleanup(c.close);return c
    def draw(self,c):self.app.processEvents();c.grab()
    def check_columns(self,c):
        cx,cy,r=c._geometry();outer=r+4*c._zoom+max(10,16*c._zoom)+6
        ring=QRectF(cx-outer,cy-outer,outer*2,outer*2)
        for i,rect in enumerate(c._placed_label_rects):
            self.assertFalse(rect.intersects(ring));self.assertTrue(QRectF(c.rect()).contains(rect))
            self.assertFalse(any(rect.intersects(other) for other in c._placed_label_rects[i+1:]))
    def test_polar_clusters_and_long_groups_stay_outside_feature_ring(self):
        c=self.canvas();sites=[CutSite('Enzyme'+str(i),i,i,i+4,1) for i in range(55)]
        sites += [CutSite('Long enzyme alias '+str(i),0,0,4,1) for i in range(12)]
        c.set_enzyme_sites(sites);self.draw(c);self.check_columns(c)
        self.assertTrue(c._enzyme_label_hits);self.assertTrue(any('…' not in text and 'Long enzyme alias 11' in text for _,_,text in c._enzyme_label_hits))
    def test_overflow_keeps_all_cut_markers_and_hidden_marker_navigation(self):
        c=self.canvas(500,360);c.set_enzyme_sites([CutSite('E'+str(i),i*10,i*10,i*10+4,1) for i in range(90)]);self.draw(c)
        self.assertGreater(c._hidden_label_count,0);self.assertEqual(len(c._enzyme_marker_hits),90)
        shown={pos for _,pos,_ in c._enzyme_label_hits}
        dot,pos,_=next(item for item in c._enzyme_marker_hits if item[1] not in shown)
        selected=[];c.position_clicked.connect(selected.append);QTest.mouseClick(c,Qt.LeftButton,pos=dot.toPoint())
        self.assertEqual(selected[-1],pos)
    def test_clicking_label_uses_recorded_cut_instead_of_label_angle(self):
        c=self.canvas();c.set_enzyme_sites([CutSite('Exact cut',20,20,24,1)]);self.draw(c)
        rect,pos,text=c._enzyme_label_hits[0];selected=[];c.position_clicked.connect(selected.append)
        QTest.mouseClick(c,Qt.LeftButton,pos=rect.center().toPoint());self.assertEqual(selected,[20])
        self.assertIn('(21)',text)
    def test_elided_label_hover_retains_full_aliases_and_escapes_markup(self):
        c=self.canvas(700,500);name='<Custom&Alias>'+('long name '*25)
        c.set_enzyme_sites([CutSite(name,50,50,54,1)]);self.draw(c)
        rect,pos,text=c._enzyme_label_hits[0];self.assertIn(name,text)
        from ui.label_layout import elide_label
        from PySide6.QtGui import QFontMetrics
        import ui.theme as theme
        metrics=QFontMetrics(theme.ui_font(8));visible=elide_label(name+' (51)',metrics,100,' (51)')
        self.assertTrue(visible.endswith('(51)'));self.assertIn('…',visible);self.assertLessEqual(metrics.horizontalAdvance(visible),100)
        with patch('ui.map_widget.QToolTip.showText') as show:
            QTest.mouseMove(c,rect.center().toPoint());self.app.processEvents()
            self.assertIn('&lt;Custom&amp;Alias&gt;',show.call_args.args[1])
            self.assertIn('long name',show.call_args.args[1])
    def test_resize_zoom_rotation_and_pan_never_force_labels_over_ring(self):
        c=self.canvas();c.set_enzyme_sites([CutSite('Enzyme '+str(i),i*17,i*17,i*17+4,1) for i in range(50)])
        for width,height,zoom,pan in [(900,650,1,QPointF()),(400,400,1,QPointF()),(700,500,1.6,QPointF(40,20)),(650,450,1,QPointF(-230,30))]:
            c.resize(width,height);c._zoom=zoom;c._pan=pan;c._rotation=27;self.draw(c);self.check_columns(c)
    def test_linear_labels_and_markers_expose_full_names_and_exact_coordinates(self):
        c=self.canvas();c.set_view_mode('linear');c.set_enzyme_sites([CutSite('Linear long name '+str(i)+' alias '*20,i*10,i*10,i*10+4,1) for i in range(80)])
        self.draw(c);self.assertEqual(len(c._enzyme_marker_hits),80)
        rect,pos,text=c._enzyme_label_hits[0];self.assertEqual(text.count('alias'),20)
        selected=[];c.position_clicked.connect(selected.append);QTest.mouseClick(c,Qt.LeftButton,pos=rect.center().toPoint());self.assertEqual(selected[-1],pos)
        self.assertFalse(any(a.intersects(b) for i,a in enumerate(c._linear_label_rects) for b in c._linear_label_rects[i+1:]))
    def test_switching_source_sites_and_visibility_clears_old_hits(self):
        c=self.canvas();c.set_enzyme_sites([CutSite('One',100,100,104,1)]);self.draw(c)
        point=c._enzyme_label_hits[0][0].center();c.set_display(enzymes=False);self.assertIsNone(c._enzyme_at(point))
        self.draw(c);self.assertEqual(c._enzyme_label_hits,[]);self.assertEqual(c._hidden_label_count,0)
        c.set_display(enzymes=True);self.draw(c);c.set_enzyme_sites([]);self.assertIsNone(c._enzyme_at(point))
        c.set_enzyme_sites([CutSite('One',100,100,104,1)]);self.draw(c);c.set_sequence(None);self.assertIsNone(c._enzyme_at(point))
    def test_rendering_and_label_navigation_do_not_edit_source_dna(self):
        c=self.canvas();c.set_enzyme_sites([CutSite('One',100,100,104,1)]);before=copy.deepcopy(c.sequence.to_dict());self.draw(c)
        QTest.mouseClick(c,Qt.LeftButton,pos=c._enzyme_label_hits[0][0].center().toPoint())
        c.rotate(25);self.draw(c);self.assertEqual(c.sequence.to_dict(),before)


if __name__=='__main__':unittest.main()
