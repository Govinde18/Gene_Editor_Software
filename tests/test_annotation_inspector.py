"""Read-only annotation inspectors isolate data and retain recorded coordinates."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QPoint,QCoreApplication,QEvent
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.engine import CoreEngine
from ui.annotation_inspector import AnnotationInspector

class AnnotationInspectorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dispose(self,w):
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def feature_source(self):
        f=Feature(name='Generated <feature>',type='gene',start=5,end=25,notes='<notes>',qualifiers={'citation':'Generated reference'})
        return Sequence(name='Generated inspector source',seq='ACGT'*30,features=[f],topology='linear'),f
    def preview(self,s):
        from ui.cloning_preview import CloningPreview
        p=CloningPreview(coordinate_input=False);p.resize(950,750);p.map.set_sequence(s);p.sync_source();p.show();self.app.processEvents();self.addCleanup(self.dispose,p);return p
    def test_feature_snapshot_is_read_only_plain_text_and_independent(self):
        s,f=self.feature_source();d=AnnotationInspector.for_feature(s,f);self.addCleanup(self.dispose,d)
        expected=s.seq[5:25];f.name='Changed';s.seq='T'*120
        self.assertTrue(d.details.isReadOnly());self.assertTrue(d.reference.isReadOnly());self.assertIn('Generated <feature>',d.details.toPlainText())
        self.assertIn('<notes>',d.details.toPlainText());self.assertEqual(d.reference_text,expected)
    def test_joined_reverse_feature_reference_uses_declared_segments_without_reverse_complement(self):
        f=Feature(name='Joined',type='gene',start=0,end=16,strand=-1,parts=[[10,16],[0,4]])
        s=Sequence(seq='AACCGGTTAACCGGTT',features=[f]);d=AnnotationInspector.for_feature(s,f);self.addCleanup(self.dispose,d)
        self.assertEqual(d.reference_text,'CCGGTT'+'AACC');self.assertIn('Strand: reverse',d.details.toPlainText());self.assertIn('11–16, 1–4',d.details.toPlainText())
    def test_circular_unrolled_feature_wraps_reference_and_linear_invalid_ranges_are_rejected(self):
        f=Feature(name='Origin',start=14,end=20);s=Sequence(seq='AACCGGTTAACCGGTT',features=[f],topology='circular')
        d=AnnotationInspector.for_feature(s,f);self.addCleanup(self.dispose,d);self.assertEqual(d.reference_text,'TTAACC')
        s.topology='linear'
        with self.assertRaises(ValueError):AnnotationInspector.for_feature(s,f)
    def test_origin_endpoint_at_zero_is_valid_but_multiple_revolutions_are_rejected(self):
        f=Feature(name='Ends at origin',start=14,end=0);s=Sequence(seq='AACCGGTTAACCGGTT',features=[f],topology='circular')
        d=AnnotationInspector.for_feature(s,f);self.addCleanup(self.dispose,d);self.assertEqual(d.reference_text,'TT')
        f.end=32
        with self.assertRaises(ValueError):AnnotationInspector.for_feature(s,f)
    def test_primer_details_distinguish_displayed_reverse_site_from_saved_primary_site(self):
        p=Primer(name='Generated primer',sequence='TTTTACGTACGT',start=2,end=10)
        s=Sequence(seq='AACCGGTTAACCGGTT'*3,primers=[p]);d=AnnotationInspector.for_primer(s,p,(20,28,-1));self.addCleanup(self.dispose,d)
        self.assertEqual(d.oligo_text,p.sequence);self.assertEqual(d.reference_text,s.seq[20:28]);self.assertIn('21–28 (reverse)',d.details.toPlainText());self.assertIn('Saved primary site: 3–10',d.details.toPlainText())
    def test_unbound_primer_can_be_inspected_at_a_displayed_origin_site(self):
        p=Primer(name='Unbound primary',sequence='ACGTACGT');s=Sequence(seq='AACCGGTTAACCGGTT',topology='circular',primers=[p])
        d=AnnotationInspector.for_primer(s,p,(14,20,1));self.addCleanup(self.dispose,d)
        self.assertEqual(d.reference_text,'TTAACC');self.assertIn('across origin',d.details.toPlainText());self.assertIn('No recorded primary site',d.details.toPlainText())
    def test_sequence_preview_context_opens_details_and_disables_feature_changes(self):
        s,f=self.feature_source();before=copy.deepcopy(s.to_dict());v=self.preview(s);v.views.setCurrentIndex(1);self.app.processEvents();c=v.viewer.canvas()
        _,r=next(c._feature_geometry(0,c._bases_per_line));point=r.center().toPoint();menu=c._context_menu(point);self.addCleanup(self.dispose,menu);actions={a.text():a for a in menu.actions()}
        self.assertFalse(actions['Edit Feature…'].isEnabled());self.assertFalse(actions['Delete Feature Annotation'].isEnabled());self.assertTrue(actions['View Feature Details…'].isEnabled())
        seen=[]
        with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.details.toPlainText()) or 0):actions['View Feature Details…'].trigger()
        self.assertEqual(len(seen),1);self.assertIn('Generated <feature>',seen[0]);self.assertEqual(s.to_dict(),before)
    def test_map_and_feature_table_activation_open_same_read_only_snapshot(self):
        s,f=self.feature_source();v=self.preview(s);seen=[]
        with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.reference_text) or 0):
            v.map.feature_double_clicked.emit(f);v.features.cellDoubleClicked.emit(0,0)
        self.assertEqual(seen,[s.seq[5:25]]*2);self.assertEqual(s.features,[f])
    def test_primer_preview_activation_carries_selected_alternate_site(self):
        s,f=self.feature_source();p=Primer(name='Primer',sequence='ACGTACGT',start=5,end=13);s.primers=[p];v=self.preview(s);v.views.setCurrentIndex(1);self.app.processEvents();source=v.viewer.sequence;primer=source.primers[0]
        v.viewer.canvas()._active_primer_site=(30,38,-1);seen=[]
        with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.details.toPlainText()) or 0):v.viewer.primer_activated.emit(primer)
        self.assertIn('31–38 (reverse)',seen[0]);self.assertEqual(p.start,5)
    def test_removed_annotation_is_not_replaced_by_a_similar_record(self):
        s,f=self.feature_source();v=self.preview(s);s.features=[f.copy()]
        with patch.object(AnnotationInspector,'exec') as opened:v.inspect_feature(f,s);opened.assert_not_called()
        self.assertIn('no longer available',v.notice.text())
    def test_read_only_canvas_and_button_cannot_enter_edit_mode(self):
        s,f=self.feature_source();v=self.preview(s);v.views.setCurrentIndex(1);v.viewer.toggle_edit_mode()
        self.assertFalse(v.viewer.is_edit_mode());self.assertFalse(v.viewer._edit_btn.isChecked());self.assertFalse(v.viewer.canvas()._blink_timer.isActive())
    def test_document_editor_retains_feature_edit_actions_and_edit_mode(self):
        from ui.sequence_viewer import SequenceViewer
        s,f=self.feature_source();core=CoreEngine();core.set_sequence(s);v=SequenceViewer(core);v.resize(950,750);v.set_sequence(s);v.show();self.app.processEvents();self.addCleanup(self.dispose,v);c=v.canvas()
        _,r=next(c._feature_geometry(0,c._bases_per_line));menu=c._context_menu(r.center().toPoint());self.addCleanup(self.dispose,menu);actions={a.text():a for a in menu.actions()}
        self.assertTrue(actions['Edit Feature…'].isEnabled());self.assertTrue(actions['Delete Feature Annotation'].isEnabled());v.toggle_edit_mode();self.assertTrue(v.is_edit_mode())

if __name__=='__main__':unittest.main()
