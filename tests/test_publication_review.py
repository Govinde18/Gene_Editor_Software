"""Print review uses a stable source snapshot and can preview without a printer job."""
import os,unittest,tempfile
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from pathlib import Path
from unittest.mock import patch
from PySide6.QtCore import Signal,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtGui import QPdfWriter,QPageSize
from core.sequence import Sequence
from ui.sequence_viewer import SequenceViewer
from ui.publication_export import PublicationExportDialog


class PublicationReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app=QApplication.instance() or QApplication([])
        # Windows' offscreen Qt plugin exposes no system fonts until registered.
        from PySide6.QtGui import QFontDatabase
        for name in ('consola.ttf','segoeui.ttf'):
            path=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'/name
            if path.exists():QFontDatabase.addApplicationFont(str(path))
    def setUp(self):
        self.source=Sequence(name='Generated print snapshot',seq='ACGT'*500,topology='linear');self.viewer=SequenceViewer();self.viewer.set_sequence(self.source);self.viewer.resize(1000,650);self.viewer.show();self.app.processEvents();self.dialog=PublicationExportDialog(self.viewer.canvas(),self.source)
    def tearDown(self):
        self.dialog.close();self.dialog.deleteLater();self.viewer.close();self.viewer.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_sequence_is_snapshot_and_modes_expose_relevant_controls(self):
        self.source.seq='T'*len(self.source);self.assertTrue(self.dialog.sequence.seq.startswith('ACGT'))
        self.assertFalse(self.dialog.start.isEnabled());self.assertTrue(self.dialog._image_width.isEnabled())
        self.dialog.mode.setCurrentIndex(1);self.assertTrue(self.dialog.start.isEnabled());self.assertFalse(self.dialog._image_width.isEnabled())
    def test_contiguous_selected_region_prefills_original_coordinates(self):
        self.viewer.select_range(123,456);dialog=PublicationExportDialog(self.viewer.canvas(),self.source)
        try:self.assertEqual((dialog.start.value(),dialog.end.value()),(124,456))
        finally:dialog.close();dialog.deleteLater()
    def test_multiregion_selection_is_not_silently_flattened(self):
        self.viewer.canvas()._select_parts([(10,40),(100,120)]);dialog=PublicationExportDialog(self.viewer.canvas(),self.source)
        try:self.assertIn('multiple regions',dialog.status.text());self.assertEqual((dialog.start.value(),dialog.end.value()),(1,2000))
        finally:dialog.close();dialog.deleteLater()
    def test_print_render_contains_searchable_selected_snapshot(self):
        import fitz
        self.dialog.mode.setCurrentIndex(1);self.dialog.start.setValue(101);self.dialog.end.setValue(200)
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'preview.pdf';writer=QPdfWriter(str(path));writer.setPageSize(QPageSize(QPageSize.A4));writer.setResolution(144)
            self.assertTrue(self.dialog.render_print(writer),self.dialog.status.text());del writer
            with fitz.open(path) as pdf:
                text=''.join(page.get_text() for page in pdf);self.assertIn('Reference bases 101',text);self.assertIn('ACGTACGTAC',text)
    def test_preview_uses_configured_page_without_sending_a_print_job(self):
        from PySide6.QtPrintSupport import QPrinter
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'preview.pdf'
            class Preview(QDialog):
                paintRequested=Signal(object)
                def __init__(inner,printer,parent):super().__init__(parent);inner.printer=printer
                def exec(inner):
                    inner.printer.setOutputFormat(QPrinter.PdfFormat);inner.printer.setOutputFileName(str(path));inner.paintRequested.emit(inner.printer);return QDialog.Rejected
            self.dialog.mode.setCurrentIndex(1)
            with patch('PySide6.QtPrintSupport.QPrintPreviewDialog',Preview):self.dialog.preview_document()
            self.assertTrue(path.exists());self.assertGreater(path.stat().st_size,1000)
    def test_print_from_cloning_preview_uses_visible_construct(self):
        from ui.main_window import MainWindow,NAV_CLONE
        from tests.test_window_view_shortcuts import Store
        with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
        try:
            window.core.set_sequence(self.source.clone());window.show();window.activateWindow();tab=window.current_tab();tab.set_nav(NAV_CLONE)
            preview=tab.cloning_panel._gibson._workflow.previews[0];preview.map.set_sequence(Sequence(name='Visible preview construct',seq='TGCA'*80,topology='linear'));preview.sync_source();preview.views.setCurrentIndex(1);self.app.processEvents();preview.viewer.canvas().setFocus();self.app.processEvents()
            window.menuBar().setFocus();self.app.processEvents()  # Menu invocation must retain the visible construct.
            def inspect(dialog):
                self.assertEqual(dialog.sequence.name,'Visible preview construct');self.assertEqual(dialog.sequence.seq,'TGCA'*80);self.assertIs(dialog.widget,preview.viewer.canvas());self.assertEqual(dialog.mode.currentIndex(),1);return QDialog.Rejected
            with patch.object(PublicationExportDialog,'exec',inspect):window._print_view()
        finally:
            window.core._set_dirty(False);window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


if __name__=='__main__':unittest.main()
