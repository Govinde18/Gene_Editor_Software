"""Proposed annotations are inspectable in independent read-only previews."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.feature_library import FeatureLibrary
from core.engine import CoreEngine
A='ACGATTCAGGCTAACGTGCA'
B='GCTATAGCGGTACATTCGGA'

class FeatureProposalPreviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,d):
        d.reject();d.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def dialog(self,seq=None,features=(),templates=None,topology='linear'):
        from ui.feature_library_dialog import FeatureLibraryDialog
        core=CoreEngine();core.set_sequence(Sequence(name='Generated proposal review',seq=seq or 'CCC'+A+'TTT'+B+'AAA',features=list(features),topology=topology))
        lib=FeatureLibrary(templates or [dict(name='Candidate A',type='gene',sequence=A,notes='<source notes>',qualifiers={'citation':'public fixture reference'}),dict(name='Candidate B',type='gene',sequence=B)])
        d=FeatureLibraryDialog(core,lib);d.resize(1180,760);d.show();self.app.processEvents();self.addCleanup(self.cleanup,d)
        with patch.object(d.job,'start'):d.detect()
        d.completed({'features':[f.to_dict() for f in lib.detect(core.sequence)]});return d,core
    def test_selected_row_previews_only_that_proposal_and_preserves_source(self):
        existing=Feature(name='Existing',start=0,end=2);d,c=self.dialog(features=[existing]);before=copy.deepcopy(c.sequence.to_dict())
        self.assertIn('Not yet added',d.proposal_label.text());self.assertIn('Candidate A',d.proposal_label.text())
        self.assertEqual([f.name for f in d.review_preview.map.sequence.features],['Existing','Candidate A'])
        self.assertEqual(d.review_preview.map._selection,(3,23));self.assertIsNot(d.review_preview.map.sequence,c.sequence)
        d.matches.setCurrentCell(1,1);self.assertEqual([f.name for f in d.review_preview.map.sequence.features],['Existing','Candidate B'])
        self.assertEqual(d.review_preview.map._selection,(26,46));self.assertEqual(c.sequence.to_dict(),before);self.assertFalse(c.can_undo)
    def test_changing_columns_and_checkboxes_does_not_rebuild_selected_preview(self):
        d,c=self.dialog();model=d.review_preview.map.sequence
        d.matches.setCurrentCell(0,0);d.matches.item(0,0).setCheckState(Qt.Unchecked);d.matches.setCurrentCell(0,2)
        self.assertIs(d.review_preview.map.sequence,model);self.assertIn('not checked',d.proposal_label.text())
    def test_preview_sequence_is_read_only_and_selected_dna_matches_candidate(self):
        d,c=self.dialog();v=d.review_preview;v.views.setCurrentIndex(1);self.app.processEvents()
        self.assertIsNone(v.viewer.core);self.assertFalse(v.viewer._edit_btn.isEnabled());self.assertEqual(v.viewer.get_selected_text(),A)
        self.app.clipboard().setText('AAA');v.viewer.canvas().paste();v.viewer.canvas().delete_selection()
        self.assertEqual(c.seq_str,'CCC'+A+'TTT'+B+'AAA');self.assertFalse(c.can_undo)
        v.map.sequence.features[-1].name='Changed preview copy';self.assertEqual(d.results[0].name,'Candidate A')
    def test_origin_crossing_preview_selects_both_parts_without_adding(self):
        text=A[12:]+'C'*60+A[:12];d,c=self.dialog(text,topology='circular',templates=[dict(name='Across origin',type='gene',sequence=A)])
        self.assertEqual([tuple(p) for p in d.review_preview.map._selection_parts],[(68,80),(0,8)])
        d.review_preview.views.setCurrentIndex(1);self.app.processEvents();self.assertEqual(d.review_preview.viewer.get_selected_text(),A)
        self.assertEqual(c.sequence.features,[])
    def test_reverse_strand_and_notes_are_preserved_in_preview(self):
        d,c=self.dialog('CCCCCC'+reverse_complement(A)+'CCC',templates=[dict(name='Reverse <alias>',type='gene',sequence=A,notes='<source notes>',qualifiers={'citation':'fixture citation'})])
        proposed=d.review_preview.map.sequence.features[-1];self.assertEqual((proposed.start,proposed.end,proposed.strand),(6,26,-1))
        self.assertEqual(d.proposal_label.textFormat(),Qt.PlainText);self.assertIn('Reverse <alias>',d.proposal_label.text())
        self.assertIn('<source notes>',d.proposal_details.toPlainText());self.assertIn('fixture citation',d.proposal_details.toPlainText())
    def test_same_region_type_and_strand_alias_starts_unchecked_but_can_be_added_explicitly(self):
        existing=Feature(name='User label',type='gene',start=3,end=23);d,c=self.dialog('CCC'+A+'TTT',features=[existing],templates=[dict(name='Candidate A',type='gene',sequence=A)])
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked);self.assertFalse(d.apply_button.isEnabled())
        self.assertIn('User label',d.proposal_details.toPlainText());self.assertIn('not checked',d.proposal_label.text())
        preview=d.review_preview.map.sequence;d.matches.item(0,0).setCheckState(Qt.Checked)
        self.assertIs(d.review_preview.map.sequence,preview);self.assertNotIn('not checked',d.proposal_label.text());self.assertEqual(len(c.sequence.features),1)
        d.apply();self.assertEqual([f.name for f in c.sequence.features],['User label','Candidate A']);c.undo();self.assertEqual([f.name for f in c.sequence.features],['User label'])
    def test_different_type_or_strand_is_not_treated_as_an_existing_alias(self):
        features=[Feature(name='Other type',type='promoter',start=3,end=23),Feature(name='Opposite',type='gene',start=3,end=23,strand=-1)]
        d,c=self.dialog('CCC'+A+'TTT',features=features,templates=[dict(name='Candidate A',type='gene',sequence=A)])
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Checked);self.assertNotIn('Existing annotation',d.proposal_details.toPlainText())
    def test_source_edit_clears_both_map_and_sequence_preview(self):
        from core.commands import InsertCommand
        d,c=self.dialog();d.review_preview.views.setCurrentIndex(1);c.do(InsertCommand(0,'A'))
        self.assertEqual(d.results,[]);self.assertIsNone(d.review_preview.map.sequence);self.assertIsNone(d.review_preview.viewer.sequence);self.assertFalse(d.apply_button.isEnabled())
        self.assertEqual(d.proposal_details.toPlainText(),'')
    def test_unannounced_source_change_cannot_display_stale_proposal(self):
        d,c=self.dialog();c.sequence.seq='A'+c.sequence.seq[1:];d.show_match(1)
        self.assertIsNone(d.review_preview.map.sequence);self.assertEqual(d.results,[]);self.assertIn('Source changed',d.status.text())

    def test_proposal_details_open_complete_read_only_snapshot_without_applying(self):
        from ui.annotation_inspector import AnnotationInspector
        d,c=self.dialog();before=copy.deepcopy(c.sequence.to_dict());seen=[]
        def capture(inspector):
            seen.append((inspector.details.toPlainText(),inspector.reference_text,inspector.details.isReadOnly()))
            return 0
        with patch.object(AnnotationInspector,'exec',new=capture):d.details_button.click()
        self.assertEqual(len(seen),1);self.assertEqual(seen[0][1:],(A,True))
        self.assertIn('Not yet added.',seen[0][0]);self.assertIn('Match method: Exact DNA search',seen[0][0])
        self.assertIn('public fixture reference',seen[0][0]);self.assertEqual(c.sequence.to_dict(),before);self.assertFalse(c.can_undo)

    def test_details_follow_reverse_and_origin_selection_and_do_not_follow_later_rows(self):
        from ui.annotation_inspector import AnnotationInspector
        d,c=self.dialog(reverse_complement(A)+'CCC'+B,templates=[dict(name='Reverse candidate',type='gene',sequence=A),dict(name='Second',type='gene',sequence=B)])
        seen=[]
        def capture(inspector):
            original=inspector.details.toPlainText();d.matches.setCurrentCell(1,1)
            self.assertEqual(inspector.details.toPlainText(),original)
            seen.append(inspector.reference_text);return 0
        with patch.object(AnnotationInspector,'exec',new=capture):d.open_proposal_details()
        self.assertEqual(seen,[reverse_complement(A)])
        origin,_=self.dialog(A[12:]+'C'*60+A[:12],topology='circular',templates=[dict(name='Across origin',type='gene',sequence=A)])
        with patch.object(AnnotationInspector,'exec',new=lambda i:seen.append(i.reference_text) or 0):origin.open_proposal_details()
        self.assertEqual(seen[-1],A)

    def test_empty_filter_and_source_changes_disable_details_and_block_stale_open(self):
        from ui.annotation_inspector import AnnotationInspector
        d,c=self.dialog();self.assertTrue(d.details_button.isEnabled())
        d.result_filter.setText('no-match-fixture');self.assertFalse(d.details_button.isEnabled())
        with patch.object(AnnotationInspector,'exec') as opened:d.open_proposal_details();opened.assert_not_called()
        d.result_filter.clear();self.assertTrue(d.details_button.isEnabled())
        c.sequence.seq='A'+c.sequence.seq[1:]
        with patch.object(AnnotationInspector,'exec') as opened:d.open_proposal_details();opened.assert_not_called()
        self.assertFalse(d.details_button.isEnabled());self.assertEqual(d.results,[])

    def test_wrapped_summary_keeps_required_height_and_notes_are_resizable(self):
        d,c=self.dialog(templates=[dict(name='Long candidate '+('label '*24),type='gene',sequence=A)])
        d.full_descriptions.setChecked(True)
        d.review_split.setSizes([800,350]);self.app.processEvents()
        label=d.proposal_label
        self.assertGreaterEqual(label.height(),label.heightForWidth(label.width()))
        self.assertIs(d.detail_split.widget(1),d.proposal_details)
        self.assertGreater(d.proposal_details.maximumHeight(),90)
        d.detail_split.setSizes([200,220]);self.app.processEvents()
        self.assertGreater(d.proposal_details.height(),90)

if __name__=='__main__':unittest.main()
