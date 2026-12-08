"""Explicit exact-evidence repairs retain source DNA, metadata and Undo states."""
import copy,unittest,tempfile
import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from pathlib import Path
from dataclasses import FrozenInstanceError
from core.common_features import default_library
from core.feature_library import FeatureLibrary
from core.sequence import Sequence
from core.primers import reverse_complement,Primer
from core.engine import CoreEngine
from core.detected_feature_repair import review_coding_orders,apply_coding_orders
from smart_tools.translation_exceptions import translated_codons

def historical(name='6xHis affinity tag',library=None,cut=30):
    library=library or default_library();t=next(t for t in library.templates if t['name']==name);text=reverse_complement('T'*20+t['sequence']+'T'*20);s=Sequence(name='Generated historical detection',seq=text[cut:]+text[:cut],topology='circular');f=next(f for f in FeatureLibrary([t]).detect(s) if f.strand==-1);f.parts=f.parts[::-1];s.features=[f];return s,f,library

class DetectedFeatureRepairTests(unittest.TestCase):
    def test_review_is_independent_and_changes_no_source_values(self):
        s,f,lib=historical();before=copy.deepcopy(s.to_dict());review=review_coding_orders(s,lib);self.assertEqual(len(review.proposals),1);p=review.proposals[0]
        self.assertEqual(p.before_parts,((48,58),(0,8)));self.assertEqual(p.after_parts,((0,8),(48,58)));self.assertEqual(p.protein_after,'HHHHHH');self.assertNotEqual(p.protein_before,p.protein_after);self.assertEqual(s.to_dict(),before)
        with self.assertRaises(FrozenInstanceError):p.name='Changed'
        f.name='Source changed';self.assertNotEqual(p.name,f.name)
    def test_apply_only_changes_checked_parts_and_is_exactly_undoable(self):
        s,f,lib=historical();s.primers=[Primer(name='Keep primer',sequence=s.seq[10:26],start=10,end=26)];s.features.append(f.copy(name='Duplicate alias'));before=copy.deepcopy(s.to_dict());core=CoreEngine();core.set_sequence(s);review=review_coding_orders(s,lib)
        self.assertEqual(len(review.proposals),2);self.assertEqual(apply_coding_orders(core,review,[1]),1);expected=copy.deepcopy(before);expected['features'][1]['parts']=[[0,8],[48,58]];self.assertEqual(core.sequence.to_dict(),expected)
        core.undo();self.assertEqual(core.sequence.to_dict(),before);core.redo();self.assertEqual(core.sequence.to_dict(),expected)
    def test_full_public_cds_restores_template_protein_and_all_codon_positions(self):
        s,f,lib=historical('sacB');core=CoreEngine();core.set_sequence(s);review=review_coding_orders(s,lib);self.assertEqual(len(review.proposals),1);apply_coding_orders(core,review,[0]);records=translated_codons(s,s.features[0]);self.assertEqual(''.join(aa for aa,pos in records),review.proposals[0].protein_after);self.assertEqual(len(records),474);self.assertTrue(review.proposals[0].protein_after.endswith('*'));self.assertEqual(len({p for aa,positions in records for p in positions}),1422)
    def test_unchanged_protein_still_requires_correct_codon_position_order(self):
        lib=FeatureLibrary([dict(name='Periodic His',type='CDS',sequence='CAT'*6,qualifiers={'translation':'HHHHHH'})]);s,f,lib=historical('Periodic His',lib,cut=29);before=[positions for aa,positions in translated_codons(s,f)];review=review_coding_orders(s,lib);self.assertEqual(len(review.proposals),1);p=review.proposals[0];self.assertEqual(p.protein_before,p.protein_after);core=CoreEngine();core.set_sequence(s);apply_coding_orders(core,review,[0]);self.assertNotEqual([positions for aa,positions in translated_codons(s,f)],before)
    def test_already_correct_positive_and_noncoding_features_are_not_repaired(self):
        s,f,lib=historical();f.parts=f.parts[::-1];self.assertFalse(review_coding_orders(s,lib).proposals);f.parts=f.parts[::-1];f.strand=1;self.assertFalse(review_coding_orders(s,lib).proposals)
        f.strand=-1;f.type='promoter';f.qualifiers.pop('translation',None);review=review_coding_orders(s,lib);self.assertFalse(review.proposals);self.assertIn('coding/translation',review.omitted[0][2])
    def test_partial_missing_or_malformed_match_provenance_never_proposes_a_repair(self):
        for key,value in [('gge_match_identity','0.99'),('gge_match_coverage','0.8'),('gge_match_identity',True),('gge_match_method','unknown'),('gge_match_template_type','gene')]:
            s,f,lib=historical();f.qualifiers[key]=value;review=review_coding_orders(s,lib);self.assertFalse(review.proposals);self.assertIn('provenance',review.omitted[0][2])
    def test_unknown_library_template_ambiguous_dna_and_frame_changes_require_review(self):
        s,f,lib=historical();f.qualifiers['gge_match_template_name']='Missing';self.assertFalse(review_coding_orders(s,lib).proposals)
        s,f,lib=historical();s.seq=s.seq[:1]+'N'+s.seq[2:];review=review_coding_orders(s,lib);self.assertFalse(review.proposals);self.assertIn('Ambiguous',review.omitted[0][2])
        for key,value in [('codon_start','2'),('transl_table','11'),('codon_start',True)]:
            s,f,lib=historical();f.qualifiers[key]=value;self.assertFalse(review_coding_orders(s,lib).proposals)
    def test_review_markers_and_programmed_translation_fields_are_never_cleared(self):
        for key,value in [('gge_translation_review','Existing uncertainty'),('ribosomal_slippage',''),('transl_except','(pos:1..3,aa:Sec)'),('anticodon','(pos:1..3,aa:Leu)'),('exception','RNA editing')]:
            s,f,lib=historical();f.qualifiers[key]=value;before=copy.deepcopy(s.to_dict());review=review_coding_orders(s,lib);self.assertFalse(review.proposals);self.assertEqual(s.to_dict(),before)
    def test_linear_topology_gaps_repeats_and_full_circle_ambiguity_are_not_inferred(self):
        s,f,lib=historical();s.topology='linear';self.assertFalse(review_coding_orders(s,lib).proposals)
        s,f,lib=historical();f.parts=[[40,50],[0,9]];self.assertFalse(review_coding_orders(s,lib).proposals)
        s,f,lib=historical();f.parts.append(f.parts[0]);self.assertFalse(review_coding_orders(s,lib).proposals)
        s,f,lib=historical();f.parts=[[20,len(s)],[0,20]];review=review_coding_orders(s,lib);self.assertFalse(review.proposals);self.assertIn('Whole-reference',review.omitted[0][2])
    def test_in_place_qualifier_edits_and_document_replacement_reject_apply_atomically(self):
        s,f,lib=historical();core=CoreEngine();core.set_sequence(s);review=review_coding_orders(s,lib);f.qualifiers['codon_start']='2';before=copy.deepcopy(s.to_dict())
        with self.assertRaisesRegex(ValueError,'document changed'):apply_coding_orders(core,review,[0])
        self.assertEqual(s.to_dict(),before);self.assertFalse(core.can_undo)
        s,f,lib=historical();review=review_coding_orders(s,lib);core.set_sequence(s.clone());before=copy.deepcopy(core.sequence.to_dict())
        with self.assertRaises(ValueError):apply_coding_orders(core,review,[0])
        self.assertEqual(core.sequence.to_dict(),before)
    def test_invalid_or_empty_checked_rows_do_not_create_history(self):
        for rows in ([],[-1],[2],[True]):
            s,f,lib=historical();core=CoreEngine();core.set_sequence(s);review=review_coding_orders(s,lib)
            with self.assertRaises(ValueError):apply_coding_orders(core,review,rows)
            self.assertFalse(core.can_undo)
    def test_equal_replacement_and_equal_record_swaps_reject_the_reviewed_identity(self):
        s,f,lib=historical();core=CoreEngine();core.set_sequence(s);review=review_coding_orders(s,lib);s.features=[f.copy()]
        with self.assertRaisesRegex(ValueError,'reviewed feature changed'):apply_coding_orders(core,review,[0])
        self.assertFalse(core.can_undo)
        s,f,lib=historical();s.features.append(f.copy());core.set_sequence(s);review=review_coding_orders(s,lib);s.features.reverse()
        with self.assertRaisesRegex(ValueError,'reviewed feature changed'):apply_coding_orders(core,review,[0])
        self.assertFalse(core.can_undo)
    def test_reference_and_feature_limits_fail_before_returning_partial_proposals(self):
        s,f,lib=historical();s.seq+='A'*200_000
        with self.assertRaises(ValueError):review_coding_orders(s,lib)
        s,f,lib=historical();s.features=[f]*5001
        with self.assertRaises(ValueError):review_coding_orders(s,lib)
    def test_saved_repaired_annotations_reopen_with_the_correct_part_order(self):
        s,f,lib=historical();core=CoreEngine();core.set_sequence(s);apply_coding_orders(core,review_coding_orders(s,lib),[0])
        with tempfile.TemporaryDirectory() as folder:
            for ext in ('.gge','.dna','.gb'):
                path=str(Path(folder)/('repaired'+ext));core.save(path);reader=CoreEngine();reader.load_file(path);self.assertEqual(reader.sequence.features[0].parts,[[0,8],[48,58]]);self.assertEqual(''.join(aa for aa,pos in translated_codons(reader.sequence,reader.sequence.features[0])),'HHHHHH')

class DetectedFeatureRepairUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def dialog(self,target_current=None):
        from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
        s,f,lib=historical();core=CoreEngine();core.set_sequence(s);d=DetectedFeatureRepairDialog(core,lib,target_current=target_current);d.show();self.app.processEvents();self.addCleanup(self.cleanup,d);return d,core
    def test_independent_before_after_map_sequence_snapshots_do_not_edit_source(self):
        d,core=self.dialog();before=copy.deepcopy(core.sequence.to_dict());self.assertEqual(d.table.rowCount(),1);self.assertTrue(d.apply_button.isEnabled())
        for preview,expected in [(d.before,'SSSPSS'),(d.after,'HHHHHH')]:
            preview.views.setCurrentIndex(1);self.app.processEvents();model=preview.viewer.sequence;self.assertIsNot(model,core.sequence);self.assertEqual(''.join(aa for aa,pos in translated_codons(model,model.features[0])),expected);self.assertIsNone(preview.viewer.core)
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.can_undo)
    def test_checked_apply_changes_parts_once_and_undo_restores_the_saved_state(self):
        from PySide6.QtCore import Qt
        d,core=self.dialog();before=copy.deepcopy(core.sequence.to_dict());d.table.item(0,0).setCheckState(Qt.Unchecked);self.assertFalse(d.apply_button.isEnabled());d.apply();self.assertEqual(d.applied_count,0)
        d.table.item(0,0).setCheckState(Qt.Checked);d.apply();self.assertEqual(d.applied_count,1);self.assertEqual(core.sequence.features[0].parts,[[0,8],[48,58]]);self.assertEqual(core.seq_str,before['seq']);core.undo();self.assertEqual(core.sequence.to_dict(),before)
    def test_stale_in_place_qualifiers_disable_apply_without_source_changes(self):
        d,core=self.dialog();core.sequence.features[0].qualifiers['codon_start']='2';before=copy.deepcopy(core.sequence.to_dict());d.apply();self.assertFalse(d.apply_button.isEnabled());self.assertIn('document changed',d.status.text());self.assertEqual(core.sequence.to_dict(),before)
    def test_unavailable_target_and_no_proposals_have_no_enabled_apply(self):
        d,core=self.dialog(lambda:False);d.apply();self.assertFalse(d.apply_button.isEnabled());self.assertFalse(core.can_undo)
        from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
        s,f,lib=historical();f.parts=f.parts[::-1];core=CoreEngine();core.set_sequence(s);other=DetectedFeatureRepairDialog(core,lib);self.addCleanup(self.cleanup,other);self.assertFalse(other.apply_button.isEnabled());self.assertEqual(other.table.rowCount(),0)
    def test_features_menu_opens_the_review_and_applies_to_the_original_document(self):
        from unittest.mock import patch
        from ui.main_window import MainWindow
        from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
        window=MainWindow();self.addCleanup(self.cleanup,window);s,f,lib=historical();window.core.set_sequence(s);seen=[]
        def apply(dialog):seen.append(dialog.review.source_name);dialog.apply();return 1
        with patch.object(DetectedFeatureRepairDialog,'exec',new=apply):window._review_detected_coding_order()
        self.assertEqual(seen,[s.name]);self.assertEqual(window.core.sequence.features[0].parts,[[0,8],[48,58]]);window.core.undo();self.assertEqual(window.core.sequence.features[0].parts,[[48,58],[0,8]]);window.core._set_dirty(False)
    def test_detect_dialog_cancels_stale_results_and_searches_again_after_repair(self):
        from unittest.mock import patch
        from ui.feature_library_dialog import FeatureLibraryDialog
        from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
        s,f,lib=historical();core=CoreEngine();core.set_sequence(s);d=FeatureLibraryDialog(core,lib);self.addCleanup(self.cleanup,d)
        def apply(dialog):dialog.apply();return 1
        with patch.object(DetectedFeatureRepairDialog,'exec',new=apply),patch.object(d.job,'start') as start:d.review_existing_coding_orders();self.assertEqual(start.call_count,1)
        self.assertEqual(core.sequence.features[0].parts,[[0,8],[48,58]]);self.assertEqual(d.results,[])

if __name__=='__main__':unittest.main()
