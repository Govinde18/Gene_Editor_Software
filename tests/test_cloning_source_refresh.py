"""Imported source annotations and open-document lists refresh without stale maps."""
import os,unittest,tempfile,copy
from pathlib import Path
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QComboBox
from PySide6.QtCore import QCoreApplication,QEvent
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.main_window import MainWindow
from ui.cloning_panel import CloningPanel
from tests.test_cloning_interface import dna

class CloningSourceRefreshTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):
        if hasattr(w,'_tabs'):
            for i in range(w._tabs.count()):
                core=getattr(w._tabs.widget(i),'core',None)
                if core is not None:core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_file_import_immediately_updates_feature_and_primer_previews_and_collection(self):
        c=CoreEngine();c.set_sequence(Sequence(seq=dna(),topology='circular'));panel=CloningPanel(c);self.addCleanup(self.cleanup,panel);g=panel._gibson
        donor=Sequence(name='Annotated donor',seq=dna(361,130),topology='linear',features=[Feature(name='Known donor feature',start=20,end=80)],primers=[Primer(name='Known donor primer',sequence=dna(361,130)[10:30],start=10,end=30)])
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'donor.gge');source=CoreEngine();source.set_sequence(donor);source.save(path);g._insert._load_path(path)
        preview=g._workflow.previews[1]
        self.assertEqual(preview.features.rowCount(),1);self.assertEqual(preview.primers.rowCount(),1)
        self.assertEqual(g._inserts.annotations()[0][0][0].name,'Known donor feature');self.assertEqual(donor.features[0].start,20)
    def test_new_open_donor_appears_on_popup_without_invalidating_product(self):
        w=MainWindow();self.addCleanup(self.cleanup,w);w.core.set_sequence(Sequence(name='Vector',seq=dna(),topology='circular'))
        g=w.current_tab().cloning_panel._gibson;g._insert.text.setPlainText(dna(362,120));g._workflow.preview();product=g._workflow._product
        donor=Sequence(name='New donor',seq=dna(363,140),topology='linear',features=[Feature(name='Imported feature',start=10,end=90)])
        w.new_tab(sequence=donor);self.assertFalse(any(g._insert.sources.itemData(i) is donor for i in range(g._insert.sources.count())))
        with patch.object(QComboBox,'showPopup'):g._insert.sources.showPopup()
        self.assertTrue(any(g._insert.sources.itemData(i) is donor for i in range(g._insert.sources.count())))
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())
        index=next(i for i in range(g._insert.sources.count()) if g._insert.sources.itemData(i) is donor)
        before=copy.deepcopy(donor.to_dict());g._insert._choose_source(index)
        self.assertEqual(g._workflow.previews[1].features.rowCount(),1);self.assertIsNot(g._insert._source_sequence,donor)
        self.assertEqual(donor.to_dict(),before);self.assertFalse(g._workflow.assemble_button.isEnabled())

    def test_gibson_genbank_import_reads_primer_sidecar_and_preserves_duplicate_records(self):
        from core.primers import save_primers
        c=CoreEngine();c.set_sequence(Sequence(seq=dna(),topology='circular'));panel=CloningPanel(c);self.addCleanup(self.cleanup,panel)
        text=dna(371,130);donor=Sequence(name='Paired GenBank donor',seq=text,topology='linear',features=[Feature(name='Donor feature',start=15,end=90)],primers=[Primer(name='Duplicate oligo',sequence=text[10:30],start=10,end=30)])
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'donor.gb');writer=CoreEngine();writer.set_sequence(donor);writer.save(path)
            save_primers(path,[copy.deepcopy(donor.primers[0]),copy.deepcopy(donor.primers[0])]);panel._gibson._insert._load_path(path)
        preview=panel._gibson._workflow.previews[1];self.assertEqual(preview.features.rowCount(),1);self.assertEqual(preview.primers.rowCount(),2)
        records=panel._gibson._insert._source_sequence.primers;self.assertIsNot(records[0],records[1]);self.assertEqual(len(donor.primers),1)

if __name__=='__main__':unittest.main()
