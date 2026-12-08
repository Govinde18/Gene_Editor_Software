"""Primer filtering and numeric sorting preserve record identity and visibility."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer
from ui.primer_panel import PrimerPanel

class PrimerBrowsingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def panel(self):
        c=CoreEngine();c.set_sequence(Sequence(seq='ACGT'*50,topology='circular',primers=[
          Primer(name='Beta <tag>',sequence='ACGTACGTACGT',start=30,end=42,strand=-1,description='<b>Literal</b>'),
          Primer(name='Alpha',sequence='GCGTACGTACGTACGTACGT',start=10,end=30,visible=False),
          Primer(name='Unknown',sequence='NNNNACGTACGT',start=-1,end=-1)]))
        p=PrimerPanel(c);p.refresh();self.addCleanup(p.close);return p.my_primers,c
    def test_filter_is_case_insensitive_and_preserves_model_and_visibility(self):
        p,c=self.panel();before=copy.deepcopy(c.sequence.to_dict());p._filter.setText('beta acgt')
        self.assertEqual([i for i in range(3) if not p._table.isRowHidden(i)],[0]);self.assertEqual(p._count.text(),'1 of 3')
        self.assertEqual(c.sequence.to_dict(),before);self.assertFalse(c.can_undo)
    def test_numeric_sort_and_actions_follow_record_identity(self):
        p,c=self.panel();target=c.sequence.primers[0];p.select_primer(target)
        p._sort_by(3);self.assertIs(p._selected(),target);self.assertEqual([x.length for x in p._rows],[12,12,20])
        p._sort_by(3);self.assertEqual([x.length for x in p._rows],[20,12,12]);self.assertIs(p._selected(),target)
        row=p._rows.index(target);p._toggle_visibility(row)
        self.assertFalse(target.visible);self.assertEqual(c.sequence.primers[1].name,'Alpha')
    def test_filter_clear_and_external_selection_reveal_preserve_identity(self):
        p,c=self.panel();target=c.sequence.primers[0];p.select_primer(target);p._filter.setText('Alpha')
        self.assertIsNone(p._selected());self.assertFalse(p._details_button.isEnabled())
        p.select_primer(target,reveal=True);self.assertEqual(p._filter.text(),'');self.assertIs(p._selected(),target)
    def test_click_does_not_run_secondary_structure_and_escapes_description(self):
        p,c=self.panel();p.select_primer(c.sequence.primers[0])
        with patch('ui.primer_panel.full_analysis',side_effect=AssertionError('Unexpected calculation')):p._on_click(0,1)
        self.assertIn('&lt;tag&gt;',p._detail.text());self.assertIn('&lt;b&gt;Literal&lt;/b&gt;',p._detail.text())
    def test_ambiguous_properties_are_unavailable_and_details_are_read_only(self):
        from ui.annotation_inspector import AnnotationInspector
        p,c=self.panel();p.select_primer(c.sequence.primers[2]);p._on_click(2,1)
        self.assertEqual(p._table.item(2,4).text(),'—');self.assertEqual(p._table.item(2,5).text(),'—')
        self.assertIn('unavailable',p._detail.text());before=copy.deepcopy(c.sequence.to_dict());seen=[]
        with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append((d.oligo_text,d.details.isReadOnly())) or 0):p._inspect_selected()
        self.assertEqual(seen,[('NNNNACGTACGT',True)]);self.assertEqual(c.sequence.to_dict(),before)
    def test_sorting_does_not_reorder_source_and_refresh_keeps_filter(self):
        p,c=self.panel();original=list(c.sequence.primers);p._sort_by(1);p._filter.setText('beta');p.refresh()
        self.assertEqual(c.sequence.primers,original);self.assertEqual(p._filter.text(),'beta')
        self.assertEqual(p._count.text(),'1 of 3')

    def test_sort_and_filter_preserve_pcr_default_order(self):
        p,c=self.panel()
        for row in range(len(p._rows)):p._table.item(row,0).setCheckState(Qt.Checked)
        before=p._checked();p._sort_by(1);p._sort_by(1);p._filter.setText('absent')
        self.assertEqual([id(x) for x in p._checked()],[id(x) for x in before])

    def test_selection_is_independent_of_visibility_and_hidden_checks_are_reported(self):
        p,c=self.panel();target=c.sequence.primers[0];self.assertEqual(p._checked(),[])
        p._table.item(0,0).setCheckState(Qt.Checked);self.assertTrue(target.visible);self.assertFalse(c.can_undo)
        p._filter.setText('Alpha');self.assertIn('1 selected (1 hidden)',p._count.text());p._apply_visibility(False)
        self.assertFalse(target.visible);c.undo();self.assertTrue(c.sequence.primers[0].visible)

    def test_disclosure_details_and_copy_retain_complete_ordered_sequence(self):
        p,c=self.panel();target=c.sequence.primers[0];p.select_primer(target);item=p._table.topLevelItem(0)
        self.assertEqual(item.childCount(),1);self.assertIn(target.sequence,item.child(0).text(0));item.setExpanded(True)
        p._sort_by(1);row=next(i for i,q in enumerate(p._rows) if q is target);self.assertTrue(p._table.topLevelItem(row).isExpanded())
        p._copy_selected();self.assertEqual(self.app.clipboard().text(),target.sequence)

    def test_eye_click_does_not_delete_emitting_tree_item_before_event_returns(self):
        from shiboken6 import isValid
        p,c=self.panel();item=p._table.topLevelItem(0);target=c.sequence.primers[0]
        p._on_click(0,8)
        self.assertTrue(isValid(item));self.assertIs(p._table.topLevelItem(0),item);self.assertFalse(target.visible)
        self.app.processEvents();self.assertIs(p._rows[0],target);self.assertEqual(p._table.topLevelItem(0).data(8,Qt.AccessibleTextRole),'Hidden')

if __name__=='__main__':unittest.main()
