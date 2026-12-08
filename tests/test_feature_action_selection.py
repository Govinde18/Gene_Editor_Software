"""Independent record selection, visibility and exact batch actions."""
import copy,unittest
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.feature_panel import FeaturePanel
from ui import theme


class FeatureActionSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def panel(self):
        a=Feature(name='Duplicate',start=0,end=12);b=a.copy();c=Feature(name='Other',start=15,end=25)
        core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*30,features=[a,b,c]))
        panel=FeaturePanel(core);panel.refresh();panel.resize(1000,500);panel.show();self.app.processEvents()
        self.addCleanup(panel.deleteLater);self.addCleanup(panel.close)
        return core,panel,a,b,c

    def test_checking_is_session_only_and_does_not_change_visibility(self):
        core,panel,a,b,c=self.panel();before=copy.deepcopy(core.sequence.to_dict());history=len(core.history)
        panel._table.item(1,0).setCheckState(Qt.Checked)
        self.assertEqual(panel._action_features(),[b]);self.assertIn('1 selected',panel._count.text())
        self.assertEqual(core.sequence.to_dict(),before);self.assertEqual(len(core.history),history);self.assertFalse(core.dirty)
        panel._table.item(1,0).setCheckState(Qt.Unchecked);self.assertEqual(panel._checked_ids,set())

    def test_hidden_feature_can_be_selected_and_eye_does_not_check_it(self):
        core,panel,a,b,c=self.panel();panel._toggle_visibility(1)
        self.assertFalse(b.visible);self.assertEqual(panel._table.item(1,0).checkState(),Qt.Unchecked)
        item=panel._table.topLevelItem(1)
        self.assertEqual(item.foreground(0).color().name(),theme.c('text_dim'))
        self.assertEqual(item.data(6,Qt.AccessibleTextRole),'Hidden')
        self.assertFalse(item.icon(6).isNull())
        panel._table.item(1,0).setCheckState(Qt.Checked);self.assertFalse(b.visible)
        history=len(core.history);panel._show_action.trigger()
        self.assertTrue(b.visible);self.assertTrue(a.visible);self.assertEqual(len(core.history),history+1)
        self.assertEqual(panel._table.item(1,0).checkState(),Qt.Checked)

    def test_actual_eye_click_and_keyboard_change_exact_duplicate(self):
        core,panel,a,b,c=self.panel();tree=panel._table
        rect=tree.visualRect(tree.model().index(1,6))
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,pos=rect.center())
        self.assertTrue(a.visible);self.assertFalse(b.visible)
        self.assertEqual(tree.item(1,0).checkState(),Qt.Unchecked)
        tree.setCurrentCell(1,6);QTest.keyClick(tree,Qt.Key_Space)
        self.assertTrue(b.visible);self.assertEqual(tree.item(1,0).checkState(),Qt.Unchecked)

    def test_filter_preserves_selection_and_select_all_only_adds_matches(self):
        core,panel,a,b,c=self.panel();panel._table.item(2,0).setCheckState(Qt.Checked)
        panel._search.setText('Duplicate');panel._select_all_matching()
        self.assertEqual(panel._checked_ids,{id(a),id(b),id(c)});self.assertEqual(len(panel._rows),2)
        self.assertIn('3 selected',panel._count.text());self.assertFalse(core.dirty)
        panel._clear_checked();self.assertEqual(panel._checked_ids,set());self.assertFalse(panel._delete_action.isEnabled())

    def test_multiple_checked_delete_is_one_undo_and_keeps_unchecked_duplicate(self):
        core,panel,a,b,c=self.panel();history=len(core.history)
        panel._table.item(1,0).setCheckState(Qt.Checked);panel._table.item(2,0).setCheckState(Qt.Checked)
        self.assertFalse(panel._edit_action.isEnabled());panel._delete_action.trigger()
        self.assertEqual(len(core.sequence.features),1);self.assertIs(core.sequence.features[0],a)
        self.assertEqual(len(core.history),history+1);core.undo()
        self.assertEqual([f.name for f in core.sequence.features],['Duplicate','Duplicate','Other'])
        core.redo();self.assertEqual(len(core.sequence.features),1)

    def test_checked_batch_hide_is_one_undo_across_filter(self):
        core,panel,a,b,c=self.panel();history=len(core.history)
        panel._table.item(1,0).setCheckState(Qt.Checked);panel._table.item(2,0).setCheckState(Qt.Checked)
        panel._search.setText('Other');panel._hide_action.trigger()
        self.assertEqual([f.visible for f in core.sequence.features],[True,False,False])
        self.assertEqual(len(core.history),history+1);core.undo();self.assertTrue(all(f.visible for f in core.sequence.features))

    def test_stale_checked_record_never_falls_back_to_an_unchecked_current_row(self):
        core,panel,a,b,c=self.panel();panel._table.item(1,0).setCheckState(Qt.Checked);panel.select_feature(a,False)
        core.sequence.features[1]=b.copy();before=copy.deepcopy(core.sequence.to_dict())
        panel._delete_feature();self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)

    def test_sequence_load_clears_session_selection(self):
        core,panel,a,b,c=self.panel();panel._select_all_matching()
        core.set_sequence(Sequence(seq='ACGT'*30,features=[a,b,c]))
        self.assertFalse(panel._checked_ids);self.assertTrue(all(panel._table.item(i,0).checkState()==Qt.Unchecked for i in range(3)))

    def test_batch_delete_ignores_stale_equal_copies_and_duplicate_requests(self):
        core,panel,a,b,c=self.panel();history=len(core.history)
        self.assertEqual(core.remove_features([b,b,a.copy()]),1)
        self.assertIs(core.sequence.features[0],a);self.assertIs(core.sequence.features[1],c)
        self.assertEqual(len(core.history),history+1)
        self.assertEqual(core.remove_features([b]),0);self.assertEqual(len(core.history),history+1)
        core.undo();self.assertEqual(len(core.sequence.features),3)

    def test_empty_core_batch_delete_is_noop(self):
        core=CoreEngine();self.assertEqual(core.remove_features([Feature()]),0);self.assertFalse(core.dirty)
