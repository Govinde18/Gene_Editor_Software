"""Filtered feature review retains source rows, checked scope and read-only state."""
import os,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
import tests.test_feature_proposal_preview as fixtures
from core.features import Feature

class FeatureReviewFilterTests(unittest.TestCase):
    cleanup=fixtures.FeatureProposalPreviewTests.cleanup
    dialog=fixtures.FeatureProposalPreviewTests.dialog
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def test_filter_and_navigation_keep_original_rows_and_matching_coordinates(self):
        d,c=self.dialog();d.result_filter.setText('candidate b 27')
        self.assertEqual(d.visible_matches(),[1]);self.assertEqual(d.matches.currentRow(),1);self.assertEqual(d.review_preview.map._selection,(26,46))
        self.assertEqual(d.result_count.text(),'1 of 2 matches');d.step_match(1);d.step_match(-1);self.assertEqual(d.matches.currentRow(),1)
    def test_empty_filter_results_clear_preview_without_clearing_checked_choices(self):
        d,c=self.dialog();d.review_preview.views.setCurrentIndex(1);d.result_filter.setText('absent')
        self.assertEqual(d.visible_matches(),[]);self.assertIsNone(d.review_preview.map.sequence);self.assertIsNone(d.review_preview.viewer.sequence)
        self.assertFalse(d.previous_match.isEnabled());self.assertFalse(d.next_match.isEnabled());self.assertTrue(d.apply_button.isEnabled())
        self.assertIn('2 checked matches hidden',d.checked_scope.text());self.assertEqual(len(d.results),2)
    def test_filter_does_not_change_add_scope_and_apply_retains_hidden_checked_match(self):
        d,c=self.dialog();dna=c.seq_str;d.result_filter.setText('Candidate B')
        self.assertIn('1 checked match hidden',d.checked_scope.text());d.apply()
        self.assertEqual([f.name for f in c.sequence.features],['Candidate A','Candidate B']);self.assertEqual(c.seq_str,dna)
        c.undo();self.assertEqual(c.sequence.features,[])
    def test_current_match_filter_preserves_snapshot_and_checkbox_state(self):
        d,c=self.dialog();model=d.review_preview.map.sequence;d.matches.item(1,0).setCheckState(Qt.Unchecked)
        d.result_filter.setText('candidate a');self.assertIs(d.review_preview.map.sequence,model);self.assertEqual(d.matches.item(1,0).checkState(),Qt.Unchecked)
        d.result_filter.clear();self.assertEqual(d.matches.currentRow(),0);self.assertEqual(d.matches.item(1,0).checkState(),Qt.Unchecked)
    def test_enter_and_shift_enter_only_step_visible_results(self):
        from unittest.mock import patch
        d,c=self.dialog();d.result_filter.setText('candidate')
        with patch.object(d,'detect') as detect:
            QTest.keyClick(d.result_filter,Qt.Key_Return);self.assertEqual(d.matches.currentRow(),1)
            QTest.keyClick(d.result_filter,Qt.Key_Return,Qt.ShiftModifier);self.assertEqual(d.matches.currentRow(),0);detect.assert_not_called()
        self.assertEqual(c.sequence.features,[])
    def test_notes_and_existing_labels_are_searchable_case_insensitively(self):
        d,c=self.dialog(features=[Feature(name='Existing alias',type='gene',start=3,end=23)])
        d.result_filter.setText('EXISTING alias');self.assertEqual(d.visible_matches(),[0]);self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked)
        d.result_filter.setText('source notes');self.assertEqual(d.visible_matches(),[0])
    def test_clearing_filter_restores_a_consistent_sequence_selection(self):
        d,c=self.dialog();d.review_preview.views.setCurrentIndex(1);d.result_filter.setText('absent');d.result_filter.clear()
        self.assertEqual(d.review_preview.viewer.get_selected_range(),(3,23));self.assertIsInstance(d.review_preview.viewer.get_selected_range(),tuple)
        d.result_filter.setText('Candidate B');self.assertEqual(d.review_preview.viewer.get_selected_range(),(26,46))
    def test_direction_words_match_even_when_names_do_not_contain_the_strand(self):
        from core.primers import reverse_complement
        d,c=self.dialog('CCC'+reverse_complement(fixtures.A)+'TTT',templates=[dict(name='Candidate A',type='gene',sequence=fixtures.A)])
        d.result_filter.setText('reverse gene');self.assertEqual(d.visible_matches(),[0]);self.assertEqual(d.review_preview.map.sequence.features[-1].strand,-1)
        d.result_filter.setText('forward');self.assertEqual(d.visible_matches(),[])
    def test_hidden_row_cannot_be_used_for_document_jump(self):
        d,c=self.dialog();requested=[];d.position_requested.connect(requested.append);d.result_filter.setText('Candidate B')
        d.jump(0,0);d.jump(1,0);self.assertEqual(requested,[26])
    def test_source_change_clears_filter_counts_and_blocks_addition(self):
        from core.commands import InsertCommand
        d,c=self.dialog();d.result_filter.setText('B');c.do(InsertCommand(0,'A'))
        self.assertEqual(d.result_count.text(),'0 of 0 matches');self.assertFalse(d.apply_button.isEnabled());self.assertIsNone(d.review_preview.map.sequence)
        self.assertEqual(d.checked_scope.text(),'0 checked in total');self.assertEqual(c.sequence.features,[])

    def test_bulk_uncheck_and_exact_check_only_change_visible_rows(self):
        d,c=self.dialog();model=d.review_preview.map.sequence
        d.result_filter.setText('4–23');d.uncheck_button.click()
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked)
        self.assertEqual(d.matches.item(1,0).checkState(),Qt.Checked)
        self.assertIn('1 checked match hidden',d.checked_scope.text());self.assertFalse(d.uncheck_button.isEnabled())
        self.assertTrue(d.check_exact_button.isEnabled());self.assertIn('not checked',d.proposal_label.text())
        d.check_exact_button.click();self.assertEqual(d.matches.item(0,0).checkState(),Qt.Checked)
        self.assertFalse(d.check_exact_button.isEnabled());self.assertIs(d.review_preview.map.sequence,model)
        self.assertEqual(c.sequence.features,[]);self.assertFalse(c.can_undo)

    def test_bulk_exact_check_excludes_existing_annotation_aliases_and_partial_matches(self):
        from unittest.mock import patch
        from core.feature_library import FeatureLibrary
        d,c=self.dialog(features=[Feature(name='Existing',type='gene',start=3,end=23)])
        d.uncheck_button.click();d.set_visible_checks(True)
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked)
        self.assertEqual(d.matches.item(1,0).checkState(),Qt.Checked)
        partial=d.results[1].copy();partial.qualifiers['gge_match_identity']='0.95';partial.type='misc_feature'
        d.completed({'features':[d.results[0].to_dict(),partial.to_dict()]})
        self.assertFalse(d.check_exact_button.isEnabled());d.set_visible_checks(True)
        self.assertEqual([d.matches.item(i,0).checkState() for i in range(2)],[Qt.Unchecked,Qt.Unchecked])
        d.matches.item(1,0).setCheckState(Qt.Checked);d.uncheck_button.click()
        self.assertEqual(d.matches.item(1,0).checkState(),Qt.Unchecked)
        self.assertEqual(len(c.sequence.features),1)

    def test_bulk_controls_disable_for_empty_filter_and_invalidate_changed_source(self):
        d,c=self.dialog();d.result_filter.setText('absent')
        self.assertFalse(d.check_exact_button.isEnabled());self.assertFalse(d.uncheck_button.isEnabled())
        d.set_visible_checks(False);self.assertEqual([d.matches.item(i,0).checkState() for i in range(2)],[Qt.Checked,Qt.Checked])
        d.result_filter.clear();c.sequence.seq='A'+c.sequence.seq[1:];d.set_visible_checks(False)
        self.assertEqual(d.results,[]);self.assertFalse(d.check_exact_button.isEnabled());self.assertFalse(d.uncheck_button.isEnabled())
        self.assertFalse(d.apply_button.isEnabled());self.assertEqual(c.sequence.features,[])

    def test_bulk_filtered_choices_apply_in_one_undo_step(self):
        d,c=self.dialog();dna=c.seq_str;d.uncheck_button.click();d.result_filter.setText('Candidate B')
        d.check_exact_button.click();d.apply()
        self.assertEqual([f.name for f in c.sequence.features],['Candidate B']);self.assertEqual(c.seq_str,dna)
        c.undo();self.assertEqual(c.sequence.features,[]);self.assertEqual(c.seq_str,dna)

if __name__=='__main__':unittest.main()
