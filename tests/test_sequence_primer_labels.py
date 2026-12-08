"""Primer painting, hit testing and selection share bounded font-aware geometry."""
import os,unittest,copy
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QPointF,QEvent
from PySide6.QtGui import QFontMetrics,QMouseEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
import ui.theme as theme

class PrimerLabelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def viewer(self,primers,seq='ACGT'*40,topology='linear',hybridization=None):
        from ui.sequence_viewer import SequenceViewer
        v=SequenceViewer();v.resize(1100,900);v.set_sequence(Sequence(name='Generated label test',seq=seq,primers=primers,topology=topology,hybridization=hybridization or {}));v.show();v.canvas().set_line_width(60);self.app.processEvents();self.addCleanup(v.close);return v,v.canvas()
    def point(self,c,rect,line=0):
        return QPointF(rect.center().x()-c.horizontalScrollBar().value(),rect.center().y()+c.line_view_y(line)).toPoint()
    def test_last_column_long_names_are_bounded_elided_and_clickable(self):
        p=Primer(name='<Alias&Name>'+('long name '*70),sequence='ACGTACGT',start=54,end=60)
        v,c=self.viewer([p]);original,arrow,label,text=next(c._primer_geometry(0))
        self.assertIn('…',text);self.assertGreaterEqual(label.left(),c._left);self.assertLessEqual(label.right(),c._x_for_index(59)+c._cw)
        point=self.point(c,label);self.assertIs(c._annotation_at(point)[1],p)
        QTest.mouseClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point);self.assertEqual(v.get_selected_range(),(54,60))
        activated=[];v.primer_activated.connect(activated.append);QTest.mouseDClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point);self.assertEqual(activated,[p])
        event=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(point),Qt.NoButton,Qt.NoButton,Qt.NoModifier);self.app.sendEvent(c.viewport(),event)
        self.assertIn('&lt;Alias&amp;Name&gt;',c.viewport().toolTip());self.assertIn('long name '*20,c.viewport().toolTip())
    def test_large_font_crowded_labels_and_arrows_have_disjoint_hit_regions(self):
        primers=[Primer(name='Crowded generated primer '+str(i),sequence='ACGTACGT',start=2+i*3,end=10+i*3,strand=1 if i<5 else -1) for i in range(10)]
        v,c=self.viewer(primers);c._label_font=theme.ui_font(15);c._layout_enzyme_labels();c._recompute_line_height();c._cache.clear();c._update_scrollbars()
        geometry=list(c._primer_geometry(0));self.assertEqual(len(geometry),10)
        self.assertGreaterEqual(c._primer_row_step,QFontMetrics(c._label_font).height()+8)
        for i,(p,arrow,label,_) in enumerate(geometry):
            self.assertGreaterEqual(label.top(),0);self.assertLess(label.bottom(),c.line_geometry(0).height)
            for q,other_arrow,other_label,_ in geometry[i+1:]:
                self.assertFalse(label.intersects(other_label));self.assertFalse(arrow.intersects(other_label));self.assertFalse(label.intersects(other_arrow))
        self.assertFalse(v.grab().isNull())
    def test_annotation_hit_does_not_cover_dna_bases(self):
        p=Primer(name='Long label '*40,sequence='ACGTACGT',start=50,end=60)
        v,c=self.viewer([p])
        for index in (0,50,59):self.assertIsNone(c._primer_at(QPointF(c._x_for_index(index),c.line_geometry(0).top_offset+c._ch/2),0))
    def test_empty_name_keeps_arrow_selection(self):
        p=Primer(name='',sequence='ACGTACGT',start=5,end=13);v,c=self.viewer([p]);_,arrow,label,text=next(c._primer_geometry(0))
        QTest.mouseClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,self.point(c,arrow));self.assertEqual(v.get_selected_range(),(5,13));self.assertEqual(text,'')
    def test_rewrap_keeps_long_name_hits_and_full_site_selection(self):
        p=Primer(name='Wrap '+('very long '*60),sequence='ACGTACGT',start=54,end=66);v,c=self.viewer([p])
        for width in (60,20,80):
            c.set_line_width(width);self.app.processEvents();line=p.start//width;_,arrow,label,_=next(c._primer_geometry(line))
            c.verticalScrollBar().setValue(c._line_offsets[line]);point=self.point(c,label,line);self.assertIs(c._annotation_at(point)[1],p)
            QTest.mouseClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point);self.assertEqual(v.get_selected_range(),(54,66))
    def test_only_clicked_hybridization_site_gets_selection_outline(self):
        p=Primer(name='Repeated',sequence='ACGTTGCAAGTC',start=2,end=14)
        seq='GG'+p.sequence+'N'*14+p.sequence+'N'*14+reverse_complement(p.sequence)+'CC'
        v,c=self.viewer([p],seq,hybridization=dict(enabled=True,min_match=12,min_tm=0))
        chosen=next(p for p in c._display_primers if p.start==28);c._select_primer(chosen)
        self.assertEqual([site.start for site in c._display_primers if c._primer_is_active(site)],[28])
        c.select_range(0,2);self.assertFalse(any(c._primer_is_active(site) for site in c._display_primers))
    def test_both_halves_of_one_circular_site_are_active(self):
        p=Primer(name='Origin',sequence='ACGTACGTACGT',start=154,end=166)
        v,c=self.viewer([p],topology='circular');part=c._display_primers[0];c._select_primer(part)
        self.assertEqual(sum(c._primer_is_active(site) for site in c._display_primers),2);self.assertEqual(v.get_selected_ranges(),[(0,6),(154,160)])
    def test_label_background_masks_enzyme_leader_lines(self):
        from restriction.digest import CutSite
        from PySide6.QtGui import QColor
        p=Primer(name='Generated primer label',sequence='ACGTACGT',start=5,end=13);v,c=self.viewer([p])
        c.set_enzyme_sites([CutSite('Enzyme leader',6,6,10,1)])
        _,_,label,_=next(c._primer_geometry(0));image=c._render_line(0,c._line_width()).toImage()
        self.assertEqual(image.pixelColor(c._x_for_index(6),int(label.top())+1),QColor(theme.c('surface')))
    def test_hidden_primers_have_no_geometry_or_hits_and_do_not_edit_source(self):
        p=Primer(name='Hidden labels',sequence='ACGTACGT',start=5,end=13);v,c=self.viewer([p]);before=copy.deepcopy(c.sequence.to_dict());_,arrow,_,_=next(c._primer_geometry(0))
        c.set_options(primers=False);self.assertEqual(list(c._primer_geometry(0)),[]);self.assertIsNone(c._primer_at(arrow.center(),0));self.assertEqual(c.sequence.to_dict(),before)

if __name__=='__main__':unittest.main()
