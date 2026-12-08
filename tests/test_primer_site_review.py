"""Review/apply, source guards, cancellation and genuine worker calculation."""
import os,unittest,random,time
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.engine import CoreEngine
from core.compatibility import content_fingerprint
from core.primer_database import preview_library_annotation


class PrimerSiteReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def review(self):
        from ui.primer_site_review import PrimerSiteReview
        core=CoreEngine();r=random.Random(150);text=''.join(r.choice('ACGT') for _ in range(180));core.set_sequence(Sequence(name='synthetic',seq=text,topology='circular'))
        entries=[dict(name='first',sequence=text[20:40]),dict(name='origin',sequence=text[-7:]+text[:7])]
        dialog=PrimerSiteReview(core,entries);self.addCleanup(self.cleanup,dialog)
        dialog.fingerprint=content_fingerprint(core.sequence)
        return core,entries,dialog
    def cleanup(self,dialog):
        from PySide6.QtCore import QCoreApplication,QEvent
        dialog.reject();dialog.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_review_check_subset_navigation_apply_and_undo(self):
        from PySide6.QtCore import Qt
        core,entries,dialog=self.review();before=core.sequence.to_dict();dialog.completed(preview_library_annotation(core.sequence,entries))
        self.assertEqual(core.sequence.to_dict(),before);self.assertEqual(dialog.table.rowCount(),2)
        self.assertIn('across origin',dialog.table.item(1,3).text())
        dialog.check_all(False);self.assertFalse(dialog.add.isEnabled());dialog.table.item(1,0).setCheckState(Qt.Checked)
        positions=[];dialog.position_requested.connect(positions.append);dialog.table.selectRow(1);dialog.show_site();self.assertEqual(positions[0].start,173)
        dialog.apply();self.assertEqual([p.name for p in core.sequence.primers],['origin']);core.undo();self.assertEqual(core.sequence.to_dict(),before)
    def test_changed_or_closed_target_cannot_apply(self):
        core,entries,dialog=self.review();dialog.completed(preview_library_annotation(core.sequence,entries));core.sequence.name='modified';dialog.apply()
        self.assertEqual(core.sequence.primers,[]);self.assertIsNone(dialog.result);self.assertIn('changed',dialog.status.text())
        dialog.fingerprint=content_fingerprint(core.sequence);dialog.completed(preview_library_annotation(core.sequence,entries));dialog.target_current=lambda:False;dialog.apply();self.assertEqual(core.sequence.primers,[])
        # Exercise a genuinely deleted Qt tab, rather than only a false callback.
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from PySide6.QtCore import QCoreApplication,QEvent
        from ui.main_window import MainWindow
        from ui.primer_database_dialog import PrimerDatabaseDialog
        from shiboken6 import isValid
        window=MainWindow();window.core.set_sequence(core.sequence.clone());tab=window.current_tab();tab.core._set_dirty(False)
        try:
            with TemporaryDirectory() as folder:
                library=PrimerDatabaseDialog(window,Path(folder)/'primers.sqlite')
                try:
                    library.database.save_many(entries);library.refresh();library.table.selectAll();library.annotate();preview=library._site_review;preview.job.cancel()
                    preview.completed(preview_library_annotation(tab.core.sequence,entries));self.assertIsNotNone(preview.result)
                    window._close_tab(window._tabs.indexOf(tab));QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete);self.assertFalse(isValid(tab))
                    self.assertFalse(preview.current());preview.apply();self.assertIsNone(preview.result);preview.run();self.assertIn('original',preview.status.text())
                finally:library.reject()
        finally:window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_cancelled_preview_does_not_change_document(self):
        core,entries,dialog=self.review();before=core.sequence.to_dict();dialog.completed(preview_library_annotation(core.sequence,entries));dialog.reject();self.assertEqual(core.sequence.to_dict(),before)
    def test_real_worker_returns_sites_without_freezing_ui(self):
        from PySide6.QtTest import QTest
        core,entries,dialog=self.review();dialog.show();dialog.run();ticks=0;started=time.monotonic()
        while dialog.job.process is not None and time.monotonic()-started<15:QTest.qWait(30);ticks+=1
        self.assertIsNone(dialog.job.process);self.assertIsNotNone(dialog.result,dialog.status.text());self.assertEqual(dialog.table.rowCount(),2);self.assertGreater(ticks,0);self.assertEqual(core.sequence.primers,[])


if __name__=='__main__':unittest.main()
