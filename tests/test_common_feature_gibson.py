"""Default common-feature search and annotated Gibson preview integration."""
import os,unittest,random,copy
from pathlib import Path
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.engine import CoreEngine
from core.common_features import default_library,starter_library
from core.compatibility import content_fingerprint

def generated():
    rng=random.Random(27027);text=''.join(rng.choice('ACGT') for _ in range(600))
    motif=starter_library().templates[0]['sequence'];return text[:100]+motif+text[100+len(motif):]

class FeatureGibsonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def core(self):
        core=CoreEngine();core.set_sequence(Sequence(name='Generated Gibson feature test',seq=generated(),topology='circular'));return core
    def dialog(self,core=None,auto=False):
        from ui.feature_library_dialog import FeatureLibraryDialog
        d=FeatureLibraryDialog(core or self.core(),auto_detect=auto);self.addCleanup(self.cleanup,d);return d
    def complete(self,d):
        with patch.object(d.job,'start'):d.detect()
        d.completed({'features':[f.to_dict() for f in d.library.detect(d.core.sequence)]})
    def panel(self):
        from ui.cloning_panel import CloningPanel
        c=self.core();p=CloningPanel(c);p.resize(1180,850);p.show();self.app.processEvents();self.addCleanup(self.cleanup,p);return c,p,p._gibson._workflow
    def test_default_library_contains_common_features_and_public_coordinate_checks(self):
        from Bio import SeqIO
        lib=default_library();self.assertEqual(len(lib.templates),102)
        r=SeqIO.read(Path(__file__).resolve().parents[1]/'third_party/common_features/L09137.2.gb','genbank')
        hits={f.name:f for f in lib.detect(Sequence(seq=str(r.seq),topology='circular'))}
        for name,expected in [('lacZ-alpha',(145,469,-1)),('pMB1 origin (pUC variant)',(866,1455,-1)),('bla',(1625,2486,-1))]:
            f=hits[name];self.assertEqual((f.start,f.end,f.strand),expected)
    def test_expression_vector_markers_have_known_coordinates_without_laci_alias_duplicates(self):
        from Bio import SeqIO
        r=SeqIO.read(Path(__file__).resolve().parents[1]/'third_party/common_features/EF442785.1.gb','genbank')
        hits=default_library().detect(Sequence(seq=str(r.seq),topology='circular'))
        laci=[f for f in hits if f.name=='lacI'];aph=[f for f in hits if f.name=='aph']
        self.assertEqual([(f.start,f.end,f.strand) for f in laci],[(3514,4597,-1)])
        self.assertEqual([(f.start,f.end,f.strand) for f in aph],[(559,1375,-1)])
        self.assertNotIn('lacIq',[f.name for f in hits])
    def test_closing_before_auto_search_starts_cancels_queued_work(self):
        d=self.dialog(auto=True)
        with patch.object(d.job,'start') as start:
            d.show();d.reject();self.app.processEvents();start.assert_not_called()
        self.assertTrue(d._closed)
    def test_opening_detect_auto_searches_without_adding_annotations(self):
        d=self.dialog(auto=True);before=d.core.sequence.to_dict();d.show()
        for _ in range(200):
            QTest.qWait(50)
            if d.results:break
        self.assertEqual(len(d.results),1,d.status.text());self.assertEqual(d.results[0].start,100)
        self.assertEqual(d.core.sequence.to_dict(),before);self.assertTrue(d.apply_button.isEnabled());self.assertEqual(d.apply_button.text(),'Add 1 Feature')
    def test_checked_apply_is_one_undo_step_and_repeat_search_has_no_duplicate(self):
        d=self.dialog();self.complete(d);text=d.core.seq_str;d.matches.item(0,0).setCheckState(Qt.Unchecked);self.assertFalse(d.apply_button.isEnabled())
        d.matches.item(0,0).setCheckState(Qt.Checked);d.apply();self.assertEqual(len(d.core.sequence.features),1);self.assertEqual(d.core.seq_str,text)
        self.complete(d);self.assertEqual(d.results,[]);d.core.undo();self.assertEqual(d.core.sequence.features,[]);self.assertEqual(d.core.seq_str,text)
    def test_unannounced_source_change_blocks_result_application_and_navigation(self):
        d=self.dialog();self.complete(d);positions=[];d.position_requested.connect(positions.append)
        d.core.sequence.seq=('A' if d.core.sequence.seq[0]!='A' else 'C')+d.core.sequence.seq[1:];d.jump(0,0);d.apply()
        self.assertEqual(positions,[]);self.assertEqual(d.core.sequence.features,[]);self.assertIn('Source changed',d.status.text())
    def test_gibson_detect_button_refreshes_map_feature_list_and_sequence_copy(self):
        from ui.feature_library_dialog import FeatureLibraryDialog
        c,p,w=self.panel();v=w.previews[0];v.views.setCurrentIndex(1);before=c.seq_str
        def inspect(d):
            self.assertEqual(len(d.library.templates),102);self.complete(d);d.apply();return 0
        with patch.object(FeatureLibraryDialog,'exec',new=inspect):v.detect_button.click()
        v.views.setCurrentIndex(0);self.app.processEvents();self.assertEqual(len(v.map.sequence.features),1);self.assertEqual(v.features.rowCount(),1)
        self.assertEqual(len(v.viewer.sequence.features),1);self.assertEqual(c.seq_str,before);self.assertTrue(v.map._label_rects)
        c.undo();self.app.processEvents();self.assertEqual(v.features.rowCount(),0);self.assertEqual(v.map.sequence.features,[])
    def test_map_controls_and_product_feature_inspection_preserve_ready_preview(self):
        c,p,w=self.panel();c.add_feature(Feature(name='Generated annotation',start=50,end=90));p._gibson._insert.text.setPlainText('ATGC'*25);w.preview();product=w._product;self.assertIsNotNone(product)
        v=w.previews[-1];v.map_widget._act_feat.setChecked(False);v.map_widget._act_lbl.setChecked(False);v.map_widget._set_view_mode('linear');v.map_widget._set_view_mode('circular');v.views.setCurrentIndex(2)
        self.assertIs(w._product,product);self.assertTrue(w.assemble_button.isEnabled());self.assertGreater(v.features.rowCount(),0)
        v._feature_row(0,0);self.assertIs(w._product,product);self.assertEqual(v.map._selection,(150,190))
    def test_feature_list_selection_sets_the_supported_vector_replacement_region(self):
        c,p,w=self.panel();c.add_feature(Feature(name='Chosen vector region',start=40,end=80));v=w.previews[0];v._feature_row(0,0)
        self.assertEqual((p._gibson._replace_start.value(),p._gibson._replace_end.value()),(41,80));self.assertEqual(v.map._selection,(40,80))
    def test_selected_document_enzyme_sites_are_forwarded_only_to_vector(self):
        from restriction.digest import CutSite
        c,p,w=self.panel();sites=[CutSite('Generated enzyme',10,10,14,1)];p.set_enzyme_sites(sites)
        v=w.previews[0];v.views.setCurrentIndex(1);self.assertEqual(v.map._enzyme_sites,sites);self.assertEqual(v.viewer.canvas()._enzyme_sites,sites)
        self.assertEqual(w.previews[1].map._enzyme_sites,[]);self.assertEqual(w.previews[-1].map._enzyme_sites,[])

if __name__=='__main__':unittest.main()
