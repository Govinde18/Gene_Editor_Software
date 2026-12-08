"""Saved assembly inspection, historical evidence and safe document navigation."""
import os, copy, unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
from core.sequence import Sequence
from core.assembly_junctions import attach_junctions


def fixture(n=500):
    sequence = Sequence(name='Synthetic saved assembly', seq=('ACGT' * ((n+3)//4))[:n], topology='circular')
    attach_junctions(sequence, [('Vector', 'Insert', 0, 'Synthetic closing convention'), ('Insert', 'Vector', 100, 'Synthetic internal convention')])
    return sequence


class AssemblyReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app = QApplication.instance() or QApplication([])

    def viewer(self, sequence=None):
        from core.engine import CoreEngine
        from ui.assembly_review import AssemblyReview
        from PySide6.QtCore import QCoreApplication, QEvent
        core = CoreEngine(); core.set_sequence(sequence or fixture())
        dialog = AssemblyReview(core)
        def close():
            dialog.reject(); dialog.deleteLater(); QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
        self.addCleanup(close)
        return core, dialog

    def test_origin_internal_flank_wrap_and_read_only_snapshot(self):
        core, dialog = self.viewer(); before = copy.deepcopy(core.sequence.to_dict())
        self.assertEqual(dialog.context()['ranges'], [[480, 500], [0, 20]])
        self.assertIsNone(dialog.preview.viewer.core)
        dialog.step(1); dialog.flank.setValue(10)
        self.assertEqual(dialog.context()['ranges'], [[90, 110]])
        self.assertEqual([tuple(r) for r in dialog.preview.viewer.get_selected_ranges()], [(90, 110)])
        dialog.step(1); self.assertEqual(dialog.table.currentRow(), 0)
        dialog.step(-1); self.assertEqual(dialog.table.currentRow(), 1)
        self.assertEqual(core.sequence.to_dict(), before)

    def test_changed_source_blocks_navigation_but_keeps_historical_copy(self):
        core, dialog = self.viewer(); original = core.seq_str; requested = []
        dialog.position_requested.connect(requested.append)
        core.sequence.seq = 'N' + original[1:]; dialog.navigate()
        self.assertEqual(requested, []); self.assertFalse(dialog.go.isEnabled())
        dialog.copy_evidence(); self.assertIn('changed', self.app.clipboard().text())
        self.assertIn('Product SHA-256', self.app.clipboard().text())
        self.assertEqual(dialog.snapshot.seq, original)
        core.sequence.seq = original; dialog.navigate(); self.assertEqual(len(requested), 1)
        core.sequence.topology = 'linear'; dialog.navigate(); self.assertEqual(len(requested), 1)

    def test_inactive_or_deleted_tab_guard_and_timer_cleanup(self):
        _, dialog = self.viewer(); dialog.target_current = lambda: False
        dialog.refresh_status(); self.assertFalse(dialog.go.isEnabled()); self.assertIn('unavailable', dialog.status.text())
        def deleted():raise RuntimeError('deleted source tab')
        dialog.target_current = deleted; dialog.navigate(); self.assertFalse(dialog.go.isEnabled())
        dialog.reject(); self.assertFalse(dialog.timer.isActive())

    def test_export_all_cancel_and_write_error_preserve_document(self):
        core, dialog = self.viewer(); before = copy.deepcopy(core.sequence.to_dict())
        with patch('ui.assembly_review.QFileDialog.getSaveFileName', return_value=('', '')):dialog.export()
        with TemporaryDirectory() as folder:
            path = Path(folder)/'review.txt'
            with patch('ui.assembly_review.QFileDialog.getSaveFileName', return_value=(str(path), '')):dialog.export()
            text = path.read_text(encoding='utf-8')
            self.assertIn('circular closure', text); self.assertIn('before base 101', text)
            with patch('ui.assembly_review.QFileDialog.getSaveFileName', return_value=(str(path), '')), patch('core.protein._atomic_text', side_effect=OSError('read only')):dialog.export()
            dialog.refresh_status(); self.assertIn('Could not export', dialog.export_status.text())
        self.assertEqual(core.sequence.to_dict(), before)

    def test_missing_stale_malformed_and_empty_junction_archives(self):
        from core.engine import CoreEngine
        from ui.assembly_review import AssemblyReview
        stale = fixture(); stale.seq = 'N' + stale.seq[1:]
        malformed = fixture(); malformed.file_metadata['assembly_junctions']['junctions'][0]['boundary'] = True
        for sequence in (Sequence(seq='ACGT'), stale, malformed):
            core = CoreEngine(); core.set_sequence(sequence)
            with self.assertRaises(ValueError):AssemblyReview(core)
        sequence = Sequence(seq='ACGT'); attach_junctions(sequence, [])
        _, dialog = self.viewer(sequence)
        self.assertFalse(dialog.go.isEnabled()); self.assertFalse(dialog.next.isEnabled())
        self.assertIn('no inter-fragment', dialog.details.toPlainText())

    def test_native_reopen_action_and_document_navigation(self):
        from core.file_io.project import write_project, read_project
        from ui.main_window import MainWindow, NAV_SEQ
        from PySide6.QtCore import QCoreApplication, QEvent
        with TemporaryDirectory() as folder:
            path = Path(folder)/'saved.gge'; write_project(fixture(), path, [])
            window = MainWindow(); window.core.set_sequence(read_project(path)[0]); window.core._set_dirty(False)
            try:
                action = next(a for a in window._actions_menu.actions() if a.text() == 'Assembly Junction Review…')
                action.trigger(); dialog = window._assembly_review_dialog; dialog.navigate()
                self.assertEqual(window.current_tab().nav_index(), NAV_SEQ)
                self.assertEqual([tuple(r) for r in window.current_viewer().get_selected_ranges()], [(480, 500), (0, 20)])
                source = window.current_tab(); window.new_tab(); dialog.navigate(); self.assertFalse(dialog.go.isEnabled())
                window._tabs.setCurrentWidget(source); dialog.navigate(); self.assertTrue(dialog.go.isEnabled())
                dialog.reject(); QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
                with patch('ui.main_window.QMessageBox.information') as info:
                    window._tabs.setCurrentIndex(1); window._show_assembly_review(); info.assert_called_once()
            finally:
                window.close(); window.deleteLater(); QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)

    def test_large_deferred_document_navigation_and_closed_source(self):
        from ui.main_window import MainWindow
        from PySide6.QtCore import QCoreApplication, QEvent
        from PySide6.QtTest import QTest
        window = MainWindow(); window.core.set_sequence(fixture(24000)); window.core._set_dirty(False)
        try:
            window._show_assembly_review(); dialog = window._assembly_review_dialog
            dialog.navigate(); QTest.qWait(100)
            self.assertEqual([tuple(r) for r in window.current_viewer().get_selected_ranges()], [(23980, 24000), (0, 20)])
            source = window.current_tab(); window.new_tab(); window._close_tab(window._tabs.indexOf(source))
            QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)
            dialog.navigate(); self.assertFalse(dialog.go.isEnabled()); dialog.reject()
        finally:
            window.close(); window.deleteLater(); QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)

    def test_filter_names_evidence_and_navigation_skip_hidden_rows(self):
        sequence=fixture()
        attach_junctions(sequence,[('Vector','Alpha',0,'Left evidence'),('Alpha','Beta',100,'Internal evidence'),('Beta','Vector',300,'Right evidence')])
        core,dialog=self.viewer(sequence);before=copy.deepcopy(core.sequence.to_dict())
        dialog.filter.setText('  bEtA  ')
        self.assertEqual(dialog.visible_rows(),[1,2]);self.assertEqual(dialog.table.currentRow(),1)
        self.assertEqual(dialog.filter_count.text(),'2 of 3 junctions')
        dialog.step(1);self.assertEqual(dialog.table.currentRow(),2)
        dialog.step(1);self.assertEqual(dialog.table.currentRow(),1)
        dialog.step(-1);self.assertEqual(dialog.table.currentRow(),2)
        dialog.filter.setText('LEFT EVIDENCE');self.assertEqual(dialog.visible_rows(),[0])
        self.assertEqual(dialog.context()['ranges'],[[480,500],[0,20]])
        self.assertEqual(core.sequence.to_dict(),before)

    def test_no_filter_matches_clear_selection_and_block_copy_and_navigation(self):
        _,dialog=self.viewer();requested=[];dialog.position_requested.connect(requested.append)
        self.app.clipboard().setText('preserve')
        from core.features import Feature
        dialog.preview.map.select_feature(Feature(name='Previously selected',start=20,end=40))
        dialog.filter.setText('absent fragment')
        self.assertIsNone(dialog.preview.map._selected_feature)
        self.assertEqual(dialog.visible_rows(),[]);self.assertFalse(dialog.go.isEnabled());self.assertFalse(dialog.copy.isEnabled())
        self.assertFalse(dialog.next.isEnabled());self.assertIn('No junctions match',dialog.details.toPlainText())
        self.assertEqual(dialog.preview.viewer.get_selected_ranges(),[])
        dialog.copy_evidence();dialog.navigate();dialog.step(1)
        self.assertEqual(self.app.clipboard().text(),'preserve');self.assertEqual(requested,[])
        dialog.filter.clear();self.assertEqual(dialog.visible_rows(),[0,1]);self.assertTrue(dialog.go.isEnabled())

    def test_filtered_copy_is_selected_only_and_export_retains_all_evidence(self):
        sequence=fixture()
        attach_junctions(sequence,[('Vector','Alpha',0,'Closing evidence'),('Alpha','Vector',100,'Internal evidence')])
        _,dialog=self.viewer(sequence);dialog.filter.setText('Internal evidence')
        dialog.copy_evidence();text=self.app.clipboard().text()
        self.assertIn('Internal evidence',text);self.assertNotIn('Closing evidence',text)
        all_text=dialog.evidence(all_rows=True)
        self.assertIn('Closing evidence',all_text);self.assertIn('Internal evidence',all_text)
        dialog.core.sequence.seq='N'+dialog.core.seq_str[1:];dialog.refresh_status()
        self.assertFalse(dialog.go.isEnabled());self.assertIn('changed',dialog.evidence(all_rows=True))

    def test_product_button_opens_review_and_plain_documents_hide_it(self):
        from ui.main_window import MainWindow
        from PySide6.QtCore import QCoreApplication,QEvent
        window=MainWindow()
        try:
            tab=window.current_tab();self.assertTrue(tab._junction_button.isHidden())
            tab.core.set_sequence(fixture());tab.core._set_dirty(False)
            self.assertFalse(tab._junction_button.isHidden());self.assertTrue(tab._junction_button.isEnabled())
            self.assertEqual(tab._junction_button.text(),'Junctions (2)')
            tab._junction_button.click();self.assertIs(window._assembly_review_dialog.core,tab.core)
            window._assembly_review_dialog.reject()
            tab.core.set_sequence(Sequence(seq='ACGT'));tab.core._set_dirty(False)
            self.assertTrue(tab._junction_button.isHidden())
        finally:
            window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_product_button_rejects_stale_coordinates_and_undo_restores_it(self):
        from ui.main_window import MainWindow
        from PySide6.QtCore import QCoreApplication,QEvent
        window=MainWindow()
        try:
            tab=window.current_tab();tab.core.set_sequence(fixture());tab.core._set_dirty(False)
            from core.commands import ReplaceCommand
            tab.core.do(ReplaceCommand(20,21,'N'))
            self.assertFalse(tab._junction_button.isEnabled());self.assertIn('no longer match',tab._junction_button.toolTip())
            tab.core.undo();self.assertTrue(tab._junction_button.isEnabled())
            tab.core.sequence.file_metadata['assembly_junctions']['version']=99;tab._refresh_junction_button()
            self.assertFalse(tab._junction_button.isEnabled());tab.core._set_dirty(False)
        finally:
            window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


if __name__ == '__main__':unittest.main()
