"""Variable annotation rows share one geometry for painting, clicks and scrolling."""
import os,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPoint,QPointF,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.sequence_viewer import SequenceViewer

class CompactSequenceLayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def viewer(self,dense=6):
        text='ACGT'*180
        primers=[Primer(name=f'Generated forward {i}',sequence=text[5:25],start=5,end=25) for i in range(dense)]
        primers += [Primer(name=f'Generated reverse {i}',sequence='ACGT'*5,start=10,end=30,strand=-1) for i in range(dense)]
        features=[Feature(name=f'Coding {i}',type='CDS',start=0,end=90) for i in range(3)]
        features += [Feature(name='Joined distant coding',type='CDS',start=270,end=600,parts=[[270,300],[570,600]])]
        v=SequenceViewer();v.resize(1050,600);v.set_sequence(Sequence(seq=text,topology='linear',features=features,primers=primers));v.canvas().set_line_width(60);v.show();self.app.processEvents();self.addCleanup(self.cleanup,v);return v,v.canvas()
    def cleanup(self,v):v.close();v.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def point(self,c,line,rect):return QPointF(rect.center().x()-c.horizontalScrollBar().value(),rect.center().y()+c.line_view_y(line)).toPoint()

    def test_empty_lines_do_not_reserve_distant_primers_features_or_coding_lanes(self):
        v,c=self.viewer();dense=c.line_geometry(0);bare=c.line_geometry(5)
        self.assertGreater(dense.height,3*bare.height);self.assertEqual((bare.fwd_rows,bare.rev_rows,bare.feature_rows,bare.coding_rows),(0,0,0,0))
        self.assertGreater(c.line_geometry(4).coding_rows,0);self.assertGreater(c.line_geometry(9).coding_rows,0)
        self.assertLess(c._line_offsets[-1],c.n_lines*c._lh*.6)
        self.assertEqual(c.verticalScrollBar().maximum(),max(0,c._line_offsets[-1]-c.viewport().height()))

    def test_dna_clicks_use_the_correct_line_after_pixel_scrolling(self):
        v,c=self.viewer()
        for line in (0,1,4,8,11):
            c.scroll_to(line*60+7);self.app.processEvents();g=c.line_geometry(line)
            point=QPoint(c._x_for_index(7)+1,round(c.line_view_y(line)+g.top_offset+c._ch/2))
            self.assertTrue(c.viewport().rect().contains(point));self.assertEqual(c._pos_at(point,False),line*60+7)
            QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=point);self.assertEqual(c.caret(),line*60+7)

    def test_oversized_block_can_scroll_to_bottom_primer_label_and_select_it(self):
        v,c=self.viewer(dense=18);self.assertGreater(c.line_geometry(0).height,c.viewport().height())
        primer,arrow,label,text=next(entry for entry in c._primer_geometry(0) if entry[0].strand==-1 and entry[0].name.endswith('17'))
        c.ensure_line_rect_visible(0,label);self.app.processEvents();point=self.point(c,0,label)
        self.assertTrue(c.viewport().rect().contains(point));self.assertIs(c._annotation_at(point)[1],primer)
        QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=point);self.assertEqual(v.get_selected_range(),(10,30))

    def test_compact_amino_acid_cell_keeps_original_codon_coordinates(self):
        v,c=self.viewer();line=9;cell=next(item for item in c._translation_geometry(540,600) if item[0][0]=='cds')
        c.ensure_line_rect_visible(line,cell[-1]);self.app.processEvents();QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=self.point(c,line,cell[-1]))
        self.assertEqual(c.selected_protein(),cell[2]);self.assertEqual(set(p for a,b in c.selected_ranges() for p in range(a,b)),set(cell[3]))

    def test_hiding_tracks_reduces_height_without_changing_selection(self):
        v,c=self.viewer();c.select_range(240,260);before=c.selected_ranges();old=c._line_offsets[-1]
        c.set_options(primers=False,features=False);self.app.processEvents()
        self.assertLess(c._line_offsets[-1],old);self.assertEqual(c.selected_ranges(),before)
        self.assertLessEqual(c.first_visible_line(),4)

    def test_fractional_dpi_pixmap_cache_survives_repaint(self):
        v,c=self.viewer(dense=1)
        with patch.object(c,'devicePixelRatioF',return_value=1.25),patch.object(c,'_render_line',wraps=c._render_line) as render:
            c._cache.clear();c.viewport().repaint();self.app.processEvents();first=render.call_count;self.assertGreater(first,0)
            c.viewport().repaint();self.app.processEvents();self.assertEqual(render.call_count,first)

    def test_amino_acid_gutter_has_one_label_per_rendered_row(self):
        v,c=self.viewer(dense=0)
        class Painter:
            def hasClipping(self):return False
            def fillRect(self,*_):pass
            def setFont(self,font):self._font=font
            def font(self):return self._font
            def setPen(self,*_):pass
            def drawText(self,point,text):
                if point.x()==3:self.labels.append((point.y(),text))
        painter=Painter();painter.labels=[];c._paint_translation_tracks(painter,0,60)
        baselines=[y for y,text in painter.labels];self.assertEqual(len(baselines),len(set(baselines)))
        self.assertEqual(len(baselines),c.line_geometry(0).coding_rows+len(c._visible_frames))

if __name__=='__main__':unittest.main()
