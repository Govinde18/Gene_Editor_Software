"""Feature actions target exact records and visibility participates in Undo."""
import copy,unittest
from unittest.mock import patch
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature


def fixture():
    a=Feature(name='Duplicate',type='gene',start=10,end=30);b=a.copy()
    core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*30,features=[a,b]));return core,a,b


class FeatureIdentityCoreTests(unittest.TestCase):
    def test_delete_second_equal_record_and_undo_redo(self):
        core,a,b=fixture();core.remove_feature(b)
        self.assertEqual(len(core.sequence.features),1);self.assertIs(core.sequence.features[0],a)
        core.undo();self.assertEqual(len(core.sequence.features),2);core.redo();self.assertEqual(len(core.sequence.features),1)

    def test_edit_second_equal_record_returns_installed_copy(self):
        core,a,b=fixture();new=b.copy(name='Changed second');saved=core.update_feature(b,new)
        self.assertIs(core.sequence.features[0],a);self.assertIs(saved,core.sequence.features[1]);self.assertIsNot(saved,new)
        core.undo();self.assertEqual([f.name for f in core.sequence.features],['Duplicate','Duplicate'])
        core.redo();self.assertEqual([f.name for f in core.sequence.features],['Duplicate','Changed second'])

    def test_stale_equal_copy_cannot_edit_delete_or_change_visibility(self):
        core,a,b=fixture();before=copy.deepcopy(core.sequence.to_dict());stale=b.copy();history=len(core.history)
        core.remove_feature(stale);self.assertIsNone(core.update_feature(stale,b.copy(name='Wrong')))
        self.assertEqual(core.set_feature_visibility([stale],False),0)
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty);self.assertEqual(len(core.history),history)

    def test_visibility_batch_is_one_edit_and_repeated_request_is_noop(self):
        core,a,b=fixture();history=len(core.history);self.assertEqual(core.set_feature_visibility([b,b,a.copy()],False),1)
        self.assertTrue(a.visible);self.assertFalse(b.visible);self.assertTrue(core.dirty);self.assertEqual(len(core.history),history+1)
        self.assertEqual(core.set_feature_visibility([b],False),0);self.assertEqual(len(core.history),history+1)
        core.undo();self.assertTrue(all(f.visible for f in core.sequence.features));core.redo()
        self.assertEqual([f.visible for f in core.sequence.features],[True,False])

    def test_no_document_feature_actions_are_safe(self):
        core=CoreEngine();f=Feature();core.remove_feature(f);self.assertIsNone(core.update_feature(f,f.copy()))
        self.assertEqual(core.set_feature_visibility([f],False),0);self.assertFalse(core.dirty)


class FeatureIdentityUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def panel(self):
        from ui.feature_panel import FeaturePanel
        core,a,b=fixture();panel=FeaturePanel(core);panel.refresh();panel.resize(900,500);panel.show();self.app.processEvents()
        self.addCleanup(panel.deleteLater);self.addCleanup(panel.close);return core,panel,a,b

    def test_map_selection_highlights_exact_duplicate_and_rejects_stale_copy(self):
        _,panel,a,b=self.panel();panel.select_feature(b,show_card=False)
        self.assertEqual(panel._table.currentRow(),1);self.assertIs(panel._selected_feature(),b)
        panel.select_feature(b.copy(),show_card=False);self.assertIsNone(panel._selected_feature())

    def test_eye_visibility_is_dirty_undoable_and_exact(self):
        from PySide6.QtCore import Qt
        core,panel,a,b=self.panel();panel._toggle_visibility(1)
        self.assertTrue(a.visible);self.assertFalse(b.visible);self.assertTrue(core.dirty)
        core.undo();self.assertTrue(all(f.visible for f in core.sequence.features))
        self.assertEqual(panel._table.item(1,0).checkState(),Qt.Unchecked)

    def test_edit_reselects_actual_installed_record(self):
        from PySide6.QtWidgets import QDialog
        core,panel,a,b=self.panel();panel.select_feature(b,show_card=False)
        with patch('ui.feature_panel.FeatureEditDialog') as dialog:
            dialog.return_value.exec.return_value=QDialog.Accepted;dialog.return_value.get_feature.return_value=b.copy(name='Edited second')
            panel._edit_feature()
        self.assertEqual(core.sequence.features[0].name,'Duplicate');self.assertEqual(panel._table.currentRow(),1)
        self.assertIs(panel._selected_feature(),core.sequence.features[1])

    def test_changed_identity_during_dialog_cannot_edit_current_equal_record(self):
        from PySide6.QtWidgets import QDialog
        core,panel,a,b=self.panel();before=copy.deepcopy(core.sequence.to_dict())
        def replace():core.sequence.features[1]=b.copy();return QDialog.Accepted
        with patch('ui.feature_panel.FeatureEditDialog') as dialog:
            dialog.return_value.exec.side_effect=replace;dialog.return_value.get_feature.return_value=b.copy(name='Wrong')
            panel._edit_feature(b)
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty);self.assertIsNone(panel._selected_feature())

    def test_stale_selected_row_cannot_delete_replacement(self):
        core,panel,a,b=self.panel();panel.select_feature(b,show_card=False);core.sequence.features[1]=b.copy()
        panel._delete_feature();self.assertEqual(len(core.sequence.features),2);self.assertFalse(core.dirty)
