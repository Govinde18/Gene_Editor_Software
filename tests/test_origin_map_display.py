"""Origin arcs and compound-feature hit identities preserve the actual annotation."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QCoreApplication,QEvent,QPointF
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from ui.map_feature_geometry import map_features,original_feature
from ui.map_widget import MapCanvas

def source(strand=1):
    parts=[[90,100],[0,15]] if strand>0 else [[0,15],[90,100]]
    f=Feature(name='Origin <feature>',type='CDS',start=0,end=100,strand=strand,parts=parts,notes='Plain <notes> & detail\nsecond line')
    return Sequence(name='Generated origin map',seq='ACGT'*25,topology='circular',features=[f]),f

class MapFeatureGeometryTests(unittest.TestCase):
    def test_intact_origin_parts_make_one_arc_on_both_strands_without_source_edits(self):
        for strand in (1,-1):
            s,f=source(strand);before=copy.deepcopy(s.to_dict());arcs=map_features(s,True)
            self.assertEqual(len(arcs),1);self.assertEqual((arcs[0].start,arcs[0].end),(90,15));self.assertIs(original_feature(arcs[0]),f)
            self.assertEqual(len(map_features(s,False)),2);self.assertEqual(s.to_dict(),before)
    def test_gaps_overlaps_repeated_parts_slippage_and_bad_order_remain_segmented(self):
        for parts,strand,q in [([[80,90],[0,10]],1,{}),([[90,100],[0,15],[0,15]],1,{}),([[90,100],[0,15]],1,{'ribosomal_slippage':''}),([[90,100],[0,15]],-1,{}),([[90,100],[0,15]],1,{'gge_translation_review':'Review coding order'}),([[20,30],[30,40]],1,{})]:
            s,f=source(strand);f.parts=parts;f.qualifiers=q;self.assertEqual(len(map_features(s,True)),len(parts));self.assertTrue(all(original_feature(x) is f for x in map_features(s,True)))
    def test_linear_source_never_merges_origin_ends_even_in_circular_view(self):
        s,f=source();s.topology='linear';self.assertEqual(len(map_features(s,True)),2)
    def test_many_adjacent_origin_parts_and_whole_circle_retain_exact_drawn_bases(self):
        for parts,strand in [([[80,90],[90,100],[0,10],[10,20]],1),([[10,20],[0,10],[90,100],[80,90]],-1),([[90,100],[0,90]],1)]:
            s,f=source(strand);f.parts=parts;arcs=map_features(s,True);self.assertEqual(len(arcs),1);arc=arcs[0];length=(arc.end-arc.start)%len(s) or len(s)
            self.assertEqual({p%len(s) for p in range(arc.start,arc.start+length)},{p for a,b in parts for p in range(a,b)})
    def test_implicit_origin_location_splits_only_for_linear_display(self):
        s,f=source();f.parts=[];f.start=90;f.end=15;self.assertIs(map_features(s,True)[0],f);self.assertEqual([(x.start,x.end) for x in map_features(s,False)],[(90,100),(0,15)])
    def test_an_empty_location_is_not_painted_as_a_whole_circle(self):
        s,f=source();f.parts=[];f.start=f.end=20;self.assertEqual(map_features(s,True),[]);self.assertEqual(map_features(s,False),[])

class OriginMapInteractionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def dispose(self,w):w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def canvas(self,strand=1):
        s,f=source(strand);c=MapCanvas();c.resize(950,700);c.set_sequence(s);c.show();self.app.processEvents();self.addCleanup(self.dispose,c);return c,s,f
    def point(self,c,bp,strand):
        cx,cy,r=c._geometry();width=max(10,16*c._zoom);radius=r+4*c._zoom+width/2 if strand>0 else r-4*c._zoom-width/2
        return c._polar(cx,cy,radius,c._bp_to_angle(bp,len(c.sequence))).toPoint()
    def test_both_sides_of_origin_click_and_hover_keep_one_original_record(self):
        for strand in (1,-1):
            c,s,f=self.canvas(strand);before=copy.deepcopy(s.to_dict());seen=[];c.feature_clicked.connect(seen.append)
            for bp in (95,5):
                point=self.point(c,bp,strand)
                self.assertIs(c._feature_at(point),f,'hit identity')
                # Send the event to this canvas: headless windows share a global
                # cursor, so moving it can otherwise target the earlier window.
                event=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(c.mapToGlobal(point)),Qt.NoButton,Qt.NoButton,Qt.NoModifier)
                QApplication.sendEvent(c,event)
                self.assertIs(c._hovered_feature,f,'hover identity')
                QTest.mouseClick(c,Qt.LeftButton,pos=point)
                self.assertIs(c._selected_feature,f,'selected identity');self.assertIs(seen[-1],f)
                self.assertIs(c._feature_at(point),f)
            self.assertEqual(s.to_dict(),before)
    def test_selected_compound_record_changes_rendering_in_circular_and_linear_views(self):
        for strand in (1,-1):
            c,s,f=self.canvas(strand)
            for mode in ('circular','linear'):
                c.set_view_mode(mode);c.select_feature(None);plain=c.grab().toImage();c.select_feature(f);selected=c.grab().toImage();self.assertNotEqual(plain,selected)
    def test_moving_within_one_compound_feature_does_not_request_redundant_hover_repaints(self):
        from unittest.mock import patch
        c,s,f=self.canvas(-1)
        with patch.object(c,'update',wraps=c.update) as repaint:
            for bp in (95,5):
                point=self.point(c,bp,-1);event=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(c.mapToGlobal(point)),Qt.NoButton,Qt.NoButton,Qt.NoModifier);QApplication.sendEvent(c,event)
                self.assertIs(c._hovered_feature,f)
                if bp==95:first=repaint.call_count;self.assertGreater(first,0)
                else:self.assertEqual(repaint.call_count,first)
    def test_removed_or_equal_replacement_record_clears_old_hover_and_selection(self):
        c,s,f=self.canvas();c.select_feature(f);c._hovered_feature=f;s.features=[f.copy()];c.refresh();self.assertIsNone(c._selected_feature);self.assertIsNone(c._hovered_feature)
        c.select_feature(f);self.assertIsNone(c._selected_feature);c.select_feature(s.features[0]);self.assertIs(c._selected_feature,s.features[0])
    def test_duplicate_names_and_equal_records_preserve_requested_identity(self):
        c,s,f=self.canvas();second=f.copy();s.features.append(second);c.select_feature(second);self.assertIs(c._selected_feature,second);c.refresh();self.assertIs(c._selected_feature,second)
        proxy=next(x for x in map_features(s,True) if original_feature(x) is second);c.select_feature(proxy);self.assertIs(c._selected_feature,second)
    def test_real_gap_does_not_become_clickable_as_one_feature(self):
        c,s,f=self.canvas();f.parts=[[80,90],[0,10]];self.assertIsNone(c._feature_at(self.point(c,95,1)));self.assertIs(c._feature_at(self.point(c,85,1)),f)
    def test_hidden_feature_tracks_do_not_capture_clicks(self):
        c,s,f=self.canvas();point=self.point(c,95,1);self.assertIs(c._feature_at(point),f);c._hovered_feature=f;c.set_display(features=False);c.grab();self.assertIsNone(c._feature_at(point));self.assertIsNone(c._hovered_feature);c.set_display(features=True);self.assertIs(c._feature_at(point),f)
    def test_zoom_rotation_and_view_switches_keep_hits_at_original_parts(self):
        c,s,f=self.canvas(-1)
        for zoom,rotation in ((.7,0),(1.2,47),(1.7,-120)):
            c._zoom=zoom;c._rotation=rotation;c.grab();self.assertIs(c._feature_at(self.point(c,95,-1)),f);self.assertIs(c._feature_at(self.point(c,5,-1)),f)
        c.set_view_mode('linear');c.grab();rect=next(rect for rect,feature in c._label_rects if original_feature(feature) is f);self.assertIs(c._feature_at(rect.center()),f)
    def test_tooltip_escapes_plain_text_and_reports_real_joined_regions(self):
        c,s,f=self.canvas(-1);text=c._feature_tooltip(f);self.assertIn('Origin &lt;feature&gt;',text);self.assertIn('Plain &lt;notes&gt; &amp; detail<br>second line',text);self.assertIn('Regions: 1–15; 91–100 (25 bp)',text)
        f.parts=[];f.start=90;f.end=15;self.assertIn('(25 bp)',c._feature_tooltip(f))

if __name__=='__main__':unittest.main()
