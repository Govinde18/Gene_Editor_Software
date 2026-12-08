"""A circular donor is one DNA arc, not a gapped joined construct."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.cloning_regions import region_intervals,region_dna,region_mapping,selection_arc
from core.cloning_annotations import transfer_segments
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from tests.test_homology_annotations import dna,coding,binding,vector

def circular_donor():
    text=dna(4001,400)
    return Sequence(name='Circular donor',seq=text,topology='circular',features=[
        Feature(name='Forward origin CDS',type='CDS',start=0,end=400,parts=[[360,400],[0,50]]),
        Feature(name='Reverse origin CDS',type='CDS',start=0,end=400,strand=-1,parts=[[0,50],[360,400]]),
        Feature(name='Cut feature',start=50,end=100)],primers=[
        Primer(name='Forward origin oligo',sequence='GGGG'+text[390:]+text[:15],start=390,end=415),
        Primer(name='Reverse origin oligo',sequence='CCCC'+reverse_complement(text[390:]+text[:15]),start=390,end=415,strand=-1),
        Primer(name='Cut oligo',sequence=text[40:70],start=40,end=70)])

class CircularRegionTests(unittest.TestCase):
    def test_coordinates_and_full_revolution_are_explicit(self):
        self.assertEqual(region_intervals(400,351,60,True),[(350,400),(0,60)])
        self.assertEqual(region_intervals(400,60,60,True),[(59,60)])
        text=dna(4002,400);self.assertEqual(region_dna(text,61,60,True),text[60:]+text[:60])
        for start,end in ((351,60),(0,60),(1,401)):
            with self.assertRaises(ValueError):region_intervals(400,start,end)

    def test_selection_accepts_only_one_connected_arc(self):
        self.assertEqual(selection_arc([(0,60),(350,400)],400,True),(350,60))
        self.assertEqual(selection_arc([(350,380),(380,400),(0,60)],400,True),(350,60))
        self.assertIsNone(selection_arc([(350,400),(0,60)],400,False))
        self.assertIsNone(selection_arc([(350,400),(0,20),(40,60)],400,True))
        self.assertEqual(selection_arc([(1,5),(5,10)],400),(1,10))

    def test_annotations_preserve_coding_order_binding_and_ordered_oligos(self):
        source=circular_donor();before=copy.deepcopy(source.to_dict())
        for reverse in (False,True):
            target=Sequence(seq=region_dna(source.seq,351,60,True,reverse),topology='linear')
            issues=[];counts=transfer_segments(source,target,region_mapping(400,351,60,True,reverse),issues=issues)
            self.assertEqual(counts,dict(features=2,primers=2,omitted=2,translation_review=0))
            for original,mapped in zip(source.features,target.features):self.assertEqual(coding(source,original),coding(target,mapped))
            for original,mapped in zip(source.primers,target.primers):
                self.assertEqual(binding(source,original),binding(target,mapped));self.assertEqual(original.sequence,mapped.sequence)
            self.assertTrue(any('Cut oligo' in s for s in issues))
        self.assertEqual(source.to_dict(),before)

class CircularRegionUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def panel(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        c=CoreEngine();c.set_sequence(vector());p=CloningPanel(c);self.addCleanup(self.cleanup,p);return c,p
    def cleanup(self,p):
        from PySide6.QtCore import QCoreApplication,QEvent
        p.close();p.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def load(self,g,source=None):
        source=source or circular_donor();g._insert.text.setPlainText(source.seq);g._insert.name.setText(source.name);g._insert._source_sequence=source.clone();g._insert.source_changed.emit()
        g._insert.start.setValue(351);g._insert.end.setValue(60);return source
    def test_all_homology_families_keep_origin_annotations(self):
        c,p=self.panel()
        for g in (p._gibson,p._in_fusion,p._nebuilder):
            source=self.load(g)
            for reverse in (False,True):
                g._insert.orientation.setCurrentIndex(int(reverse));g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);g._workflow.preview()
                product=g._workflow._product;self.assertIsNotNone(product,g._result.toPlainText())
                self.assertEqual(g._plan.annotation_counts['donor'],dict(features=2,primers=2,omitted=2,translation_review=0))
                for f in source.features[:2]:self.assertEqual(coding(product,next(q for q in product.features if q.name==f.name)),coding(source,f))
                for primer in source.primers[:2]:self.assertEqual(binding(product,next(q for q in product.primers if q.name==primer.name)),binding(source,primer))
                self.assertEqual(g._workflow.fragment_map._selection_parts,[(350,400),(0,60)])
    def test_fragment_feature_and_sequence_selection_set_origin_coordinates(self):
        c,p=self.panel();g=p._gibson;source=self.load(g);g._insert.start.setValue(1);g._insert.end.setValue(400)
        g._workflow.fragment_map.feature_clicked.emit(source.features[0]);self.assertEqual((g._insert.start.value(),g._insert.end.value()),(361,50))
        preview=g._workflow.previews[1];preview.views.setCurrentIndex(1);self.app.processEvents()
        preview.viewer.canvas()._select_parts([(350,400),(0,60)])
        self.assertEqual((g._insert.start.value(),g._insert.end.value()),(351,60))
        preview.viewer.canvas()._select_parts([(350,400),(0,20),(40,60)])
        self.assertEqual((g._insert.start.value(),g._insert.end.value()),(351,60));self.assertIn('contiguous',preview.notice.text())
    def test_editing_dna_detaches_circular_snapshot_and_blocks_wrap(self):
        c,p=self.panel();g=p._gibson;self.load(g);self.assertEqual(len(g._insert.sequence()),110)
        g._insert.text.setPlainText('A'+g._insert._raw_sequence()[1:]);g._insert.start.setValue(351);g._insert.end.setValue(60)
        self.assertIsNone(g._insert._source_sequence)
        with self.assertRaises(ValueError):g._inserts.fragments()
        g._workflow.preview();self.assertIsNone(g._workflow._product)
    def test_use_selection_retains_snapshot_and_origin_arc(self):
        from ui.sequence_viewer import SequenceViewer
        c,p=self.panel();g=p._gibson;v=SequenceViewer();self.addCleanup(self.cleanup,v);source=circular_donor();v.set_sequence(source);v.canvas()._select_parts([(350,400),(0,60)])
        g._insert._get_viewer=lambda:v;g._insert._use_selection();self.assertEqual(g._insert.sequence(),source.seq[350:]+source.seq[:60]);self.assertIsNot(g._insert._source_sequence,source)
        self.assertEqual(len(g._inserts.prepared_sources()[0][0].primers),2)
        v.canvas()._select_parts([(10,20),(30,40)]);old=g._insert.sequence();g._insert._use_selection();self.assertEqual(g._insert.sequence(),old)
    def test_moving_donor_rows_restores_circular_state(self):
        c,p=self.panel();g=p._gibson;source=self.load(g);g._inserts.add();g._insert.text.setPlainText('ACGT'*30);g._inserts.move(-1);g._inserts.list.setCurrentRow(1)
        self.assertEqual(g._insert.sequence(),source.seq[350:]+source.seq[:60]);self.assertIn('crosses',g._insert.region_note.text())
