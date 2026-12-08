import copy,unittest
from unittest.mock import patch
from PySide6.QtCore import Qt,QPoint
from PySide6.QtGui import QFont
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication,QTreeWidgetItem
from core.oligo_properties import oligo_properties,MAX_ANALYZED_BASES
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer
from ui.primer_panel import PrimerPanel
from ui.primer_record_tree import PrimerRecordTree


class OligoPropertiesTests(unittest.TestCase):
    def test_exact_calculation_uses_complete_ordered_oligo(self):
        from primer_design.tm_calculator import tm_nearest_neighbor
        oligo='TTGGGACGTTGCAAGTCCTGA';result=oligo_properties(oligo)
        self.assertEqual(result.tm,tm_nearest_neighbor(oligo));self.assertNotEqual(result.tm,tm_nearest_neighbor(oligo[5:]))
        self.assertAlmostEqual(result.gc,(oligo.count('C')+oligo.count('G'))/len(oligo)*100)
    def test_ambiguous_bases_are_unavailable_not_discarded(self):
        for oligo in ('ACGTNACGT','RACGTACGT','ACGT-ACGT'):
            result=oligo_properties(oligo);self.assertIsNone(result.tm);self.assertIsNone(result.gc);self.assertTrue(result.reason)
    def test_short_and_empty_sequences_have_no_made_up_temperature(self):
        self.assertIsNone(oligo_properties('').tm);self.assertIsNone(oligo_properties('A').tm)
        self.assertEqual(oligo_properties('G').gc,100)
    def test_analysis_is_bounded_before_thermodynamics(self):
        with patch('primer_design.tm_calculator.tm_nearest_neighbor',side_effect=AssertionError('Oversized analysis')):
            result=oligo_properties('A'*(MAX_ANALYZED_BASES+1))
        self.assertIsNone(result.tm);self.assertIn('10,000',result.reason)


class PrimerPresentationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def panel(self,primers=None):
        primers=primers or [Primer(name='Second',sequence='TTGGGACGTTGCAAGTCCTGA',start=10,end=26,tm=99),Primer(name='First',sequence='ACGTACGTACGT',start=35,end=47,strand=-1,tm=0),Primer(name='Unknown',sequence='NNNNACGTACGT',visible=False)]
        core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*40,primers=primers));before=copy.deepcopy(core.sequence.to_dict())
        outer=PrimerPanel(core);outer.refresh();outer.resize(1000,650);outer.show();self.app.processEvents();panel=outer.my_primers
        self.addCleanup(outer.deleteLater);self.addCleanup(outer.close);return core,panel,before
    def test_browsing_does_not_rewrite_imported_or_missing_temperature(self):
        core,panel,before=self.panel();panel.select_primer(core.sequence.primers[0]);panel._on_click(0,1);panel._sort_by(4);panel.refresh()
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)
        row=next(i for i,p in enumerate(panel._rows) if p is core.sequence.primers[0])
        self.assertEqual(panel._table.item(row,4).text(),f'{oligo_properties(core.sequence.primers[0].sequence).tm:.1f}')
        self.assertIn('Full oligo Tm',panel._table.headerItem().text(4))
    def test_find_actions_and_options_share_a_compact_toolbar(self):
        core,panel,before=self.panel()
        widgets=[panel._filter,panel._actions_button,panel._count,panel._details_button,panel._btn_pcr,panel._options_button]
        centers=[w.geometry().center().y() for w in widgets];self.assertLess(max(centers)-min(centers),5)
        self.assertLess(panel._table.geometry().top(),80)
        texts=[action.text() for action in panel._actions_button.menu().actions()]
        self.assertIn('Add Primer…',texts);self.assertIn('Show Selected Primers',texts);self.assertIn('Create Primer from Selection…',texts)
        self.assertEqual(core.sequence.to_dict(),before)
    def test_matching_checks_preserve_hidden_choices_visibility_and_pcr_order(self):
        core,panel,before=self.panel();panel._table.item(0,0).setCheckState(Qt.Checked)
        panel._filter.setText('First');panel._set_matching_checks(True)
        self.assertEqual([p.name for p in panel._checked()],['Second','First'])
        panel._sort_by(1);self.assertEqual([p.name for p in panel._checked()],['Second','First'])
        panel._set_matching_checks(False);self.assertEqual(panel._checked(),[]);self.assertEqual(core.sequence.to_dict(),before)
    def test_sort_menu_and_highlight_actions_follow_exact_record(self):
        core,panel,before=self.panel();target=core.sequence.primers[0];panel.select_primer(target)
        sorting=next(a.menu() for a in panel._options_button.menu().actions() if a.text()=='Sort By')
        next(a for a in sorting.actions() if a.text()=='Length').trigger()
        self.assertIs(panel._selected(),target);self.assertTrue(panel._edit_action.isEnabled())
        panel._filter.setText('First');self.assertFalse(panel._edit_action.isEnabled());self.assertFalse(panel._copy_action.isEnabled())
        self.assertEqual(core.sequence.to_dict(),before)
    def test_ambiguous_properties_remain_unavailable(self):
        core,panel,before=self.panel();panel.select_primer(core.sequence.primers[2]);panel._on_click(2,1)
        self.assertEqual(panel._table.item(2,4).text(),'—');self.assertEqual(panel._table.item(2,5).text(),'—')
        self.assertIn('unavailable',panel._detail.text());self.assertEqual(core.sequence.to_dict(),before)
    def test_very_long_disclosure_is_bounded_and_source_remains_complete(self):
        primer=Primer(name='Long ordered oligo',sequence='A'*(MAX_ANALYZED_BASES+1),tm=77)
        core,panel,before=self.panel([primer]);text=panel._table.topLevelItem(0).child(0).text(0)
        self.assertLess(len(text),1000);self.assertIn('first 300',text);self.assertIn('10,000',text)
        self.assertEqual(core.sequence.to_dict(),before);self.assertEqual(primer.tm,77)


class RecordDisclosureGestureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def tree(self):
        tree=PrimerRecordTree(2);tree.setHeaderLabels(['Primer','Length']);tree.setColumnWidth(0,300)
        for i in range(3):
            tree.addTopLevelItem(QTreeWidgetItem([f'Primer {i}','20']));tree.add_details(i,'Ordered primer\nACGTACGTACGTACGTACGT',QFont())
        tree.resize(600,400);tree.show();self.app.processEvents();self.addCleanup(tree.deleteLater);self.addCleanup(tree.close);return tree
    def test_alt_disclosure_expands_and_collapses_all_records(self):
        from ui import motion
        original=motion.reduced();motion.set_reduced(True);self.addCleanup(motion.set_reduced,original)
        tree=self.tree();rect=tree.visualItemRect(tree.topLevelItem(0));point=QPoint(rect.left()-8,rect.center().y())
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,Qt.AltModifier,point)
        self.assertTrue(all(tree.topLevelItem(i).isExpanded() for i in range(3)))
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,Qt.AltModifier,point)
        self.assertTrue(all(not tree.topLevelItem(i).isExpanded() for i in range(3)))
    def test_alt_record_body_does_not_expand_all(self):
        tree=self.tree();rect=tree.visualItemRect(tree.topLevelItem(0))
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,Qt.AltModifier,QPoint(rect.left()+80,rect.center().y()))
        self.assertTrue(all(not tree.topLevelItem(i).isExpanded() for i in range(3)))
