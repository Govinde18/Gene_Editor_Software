import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import copy,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from core.alignment_document import AlignmentDocument,content
from core.alignment_io import read_alignment,write_alignment,validate_alignment


def alignment(rows=None):return dict(format='gge-alignment',version=1,name='Synthetic comparison',molecule='DNA',names=['reference','sample'],rows=rows or ['AC--GT','AT--GT'])


class AlignmentModelTests(unittest.TestCase):
    def test_trim_gap_columns_and_exact_undo_redo(self):
        original=alignment();d=AlignmentDocument(original,'saved.ggealign');self.assertFalse(d.dirty)
        d.remove_gap_columns();self.assertEqual(d.record['rows'],['ACGT','ATGT']);self.assertTrue(d.dirty)
        d.undo();self.assertEqual(d.record,original);self.assertFalse(d.dirty);d.redo();self.assertEqual(d.record['rows'],['ACGT','ATGT'])
        d.keep_columns(1,3);self.assertEqual(d.record['rows'],['CG','TG']);self.assertEqual(original,alignment())
    def test_names_and_invalid_operations_are_atomic(self):
        d=AlignmentDocument(alignment());before=copy.deepcopy(d.record)
        for operation in (lambda:d.rename_row(1,'reference'),lambda:d.rename_row(0,'bad\nname'),lambda:d.keep_columns(5,2),lambda:d.rename_row(9,'x')):
            with self.assertRaises(ValueError):operation()
            self.assertEqual(d.record,before)
        self.assertFalse(d._undo)
    def test_declared_molecule_and_saved_context_validation(self):
        data=alignment();data['rows']=['ME--FW','MR--YW']
        with self.assertRaises(ValueError):validate_alignment(data)
        data['molecule']='protein';validate_alignment(data)
        for context in ({'row':2,'start':0,'end':1},{'row':0,'start':4,'end':2},[]):
            data['workspace']=context
            with self.assertRaises(ValueError):validate_alignment(data)
    def test_undo_is_bounded_and_navigation_is_not_content(self):
        d=AlignmentDocument(alignment(),'a.ggealign')
        d.record['workspace']={'row':1,'start':1,'end':3};self.assertFalse(d.dirty)
        for i in range(40):d.rename_row(0,'row'+str(i))
        self.assertEqual(len(d._undo),30)
    def test_empty_alignment_is_not_created_by_gap_cleanup(self):
        d=AlignmentDocument(alignment(['--..','..--']))
        with self.assertRaises(ValueError):d.remove_gap_columns()
        self.assertEqual(d.record['rows'],['--..','..--'])


class AlignmentUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def window(self):
        from ui.main_window import MainWindow
        w=MainWindow();self.addCleanup(self.cleanup,w);return w
    def cleanup(self,w):
        for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        for a in w._alignment_windows:a._close_approved=True;a.close()
        with patch('PySide6.QtWidgets.QMessageBox.question',return_value=__import__('PySide6.QtWidgets',fromlist=['QMessageBox']).QMessageBox.Discard):w.close()
        from PySide6.QtCore import QCoreApplication,QEvent
        w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_open_native_clean_and_standard_import_unsaved(self):
        w=self.window()
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'saved.ggealign';write_alignment(alignment(),p);w.open_path(str(p));native=w._alignment_windows[-1]
            self.assertFalse(native.document.dirty);self.assertTrue(native.maybe_save())
            p=Path(folder)/'source.aln';write_alignment(alignment(),p);before=p.read_bytes();w.open_path(str(p));imported=w._alignment_windows[-1]
            self.assertTrue(imported.document.dirty);self.assertIsNone(imported.document.path);self.assertEqual(p.read_bytes(),before)
    def test_save_all_native_roundtrip_and_context(self):
        w=self.window();a=w._show_alignment(alignment());a.row.setCurrentIndex(1);a.start.setValue(2);a.end.setValue(5);a.select_range()
        self.assertIn(a,w._modified_documents())
        from ui.modified_documents import ModifiedDocumentsDialog
        dialog=ModifiedDocumentsDialog([a],w);self.assertEqual(dialog.table.item(0,2).text(),'Alignment');dialog.close()
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'a.ggealign')
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(p,'')):self.assertTrue(w._save_all())
            self.assertFalse(a.document.dirty);b=w._show_alignment(read_alignment(p),p)
            self.assertEqual((b.row.currentIndex(),b.start.value(),b.end.value()),(1,2,5))
            self.assertEqual(b.text.textCursor().selectedText(),'C--G' if b.row.currentIndex()==0 else 'T--G')
    def test_cancel_close_and_save_failure_preserve_data(self):
        from PySide6.QtWidgets import QMessageBox
        w=self.window();a=w._show_alignment(alignment())
        with patch('PySide6.QtWidgets.QMessageBox.question',return_value=QMessageBox.Cancel):self.assertFalse(a.close())
        self.assertFalse(a._closed_document)
        with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=('','')):self.assertFalse(a.save())
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'original.ggealign');Path(p).write_bytes(b'original')
            with patch('PySide6.QtWidgets.QFileDialog.getSaveFileName',return_value=(p,'')),patch('ui.alignment_workspace.write_alignment',side_effect=OSError('blocked')):self.assertFalse(a.save())
            self.assertEqual(Path(p).read_bytes(),b'original');self.assertTrue(a.document.dirty)
    def test_columns_gap_mapping_copy_and_edit_undo(self):
        w=self.window();a=w._show_alignment(alignment());a.start.setValue(3);a.end.setValue(4);a.select_range();self.assertIn('gap (no residue)',a.status.text())
        a.copy_columns();self.assertEqual(self.app.clipboard().text(),'>reference\n--\n>sample\n--')
        a.remove_gaps();self.assertEqual(a.data['rows'],['ACGT','ATGT']);a.step(False);self.assertEqual(a.data['rows'],alignment()['rows'])
        a.start.setValue(2);a.end.setValue(5);a.trim();self.assertEqual(a.data['rows'],['C--G','T--G']);a.step(False);a.step(True);self.assertEqual(a.data['rows'],['C--G','T--G'])
    def test_alignment_name_search_open_buffers_stale_guards_and_files(self):
        from core.project_index import search_index
        w=self.window();a=w._show_alignment(alignment())
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'saved.ggealign';write_alignment(alignment(),p)
            result=search_index(folder,'Synthetic',mode='documents',overlays=w._search_buffers())
            live=next(h for h in result['hits'] if h['source']=='buffer');disk=next(h for h in result['hits'] if h['source']=='file')
            self.assertTrue(w._open_project_hit(live));a.document.rename_row(0,'changed');self.assertFalse(w._open_project_hit(live))
            self.assertTrue(w._open_project_hit(disk));self.assertFalse(w._alignment_windows[-1].document.dirty)
    def test_large_pages_unicode_names_and_cross_block_copy(self):
        w=self.window();data=alignment(['ACGT'*250,'ACGT'*250]);data['names'][0]='🧬 reference';a=w._show_alignment(data)
        a.start.setValue(398);a.end.setValue(407);a.select_range();self.assertEqual(a.page.value(),1);a.copy_columns()
        self.assertIn(data['rows'][0][397:407],self.app.clipboard().text())
        a.start.setValue(805);a.end.setValue(805);a.select_range();self.assertEqual(a.page.value(),3);self.assertEqual(a.text.textCursor().selectedText(),data['rows'][0][804])
    def test_msa_result_opens_independent_managed_document(self):
        from ui.msa_dialog import MSADialog
        from smart_tools.msa import align_multiple
        from dataclasses import asdict
        w=self.window();d=MSADialog(w);d.alignment_requested.connect(w._show_alignment)
        d.completed(asdict(align_multiple(['a','b'],['ACGTAC','ACGAC'])));self.assertTrue(d.open_document_button.isEnabled());d.open_document()
        a=w._alignment_windows[-1];self.assertEqual(a.data['rows'],d.result.rows);self.assertTrue(a.document.dirty)
        d.invalidate();self.assertIsNone(d.result);self.assertEqual(a.data['rows'],a.document.record['rows']);d.close()
    def test_recovery_of_clean_alignment_context_and_closed_exclusion(self):
        from core.recovery import RecoveryStore
        w=self.window()
        with tempfile.TemporaryDirectory() as folder:
            native=str(Path(folder)/'saved.ggealign');write_alignment(alignment(),native)
            a=w._show_alignment(read_alignment(native),native);a.start.setValue(4);a.end.setValue(6)
            manager=w.enable_recovery(str(Path(folder)/'recover'),review=False);self.assertTrue(manager.write_document(a))
            manager.store.close();other=RecoveryStore(str(Path(folder)/'recover'))
            try:
                entries=other.discover();self.assertEqual(len(entries),1);record,data=other.read(entries[0]);self.assertEqual(data['kind'],'alignment')
                restored=w._show_alignment(record);self.assertEqual((restored.start.value(),restored.end.value()),(4,6));self.assertTrue(restored.document.dirty)
            finally:other.close(clean=True)
            a._close_approved=True;a.close();self.assertFalse(manager.write_document(a))
