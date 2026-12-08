"""Independent imported records and coordinate-safe selected DNA products."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from io import StringIO
from unittest.mock import patch
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,FeatureLocation,CompoundLocation
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.sequence_collection import read_collection
from core.sequence_extract import extract_selection


class CollectionExtractTests(unittest.TestCase):
    def test_fasta_import_keeps_records_separate_and_rejects_bad_record(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/"records.fasta"
            path.write_text(">first description\nACGT\n>second\nTTTT\n")
            records=read_collection(path)
            self.assertEqual([(s.name,s.seq) for s in records],[("first","ACGT"),("second","TTTT")])
            self.assertEqual(records[0].description,"description")
            path.write_text(">first\nACGT\n>bad\nACGT!\n")
            with self.assertRaisesRegex(ValueError,"Record 2"):read_collection(path)

    def test_genbank_records_retain_topology_and_compound_features(self):
        record=SeqRecord(Seq("ACGT"*10),id="joined",name="joined",
            annotations={"molecule_type":"DNA","topology":"circular"})
        record.features=[SeqFeature(CompoundLocation([FeatureLocation(30,40,strand=1),FeatureLocation(0,6,strand=1)]),
            type="CDS",qualifiers={"label":["origin CDS"],"note":["one","two"]})]
        other=SeqRecord(Seq("AAAACCCC"),id="other",annotations={"molecule_type":"DNA"})
        with TemporaryDirectory() as folder:
            path=Path(folder)/"collection.gb";SeqIO.write([record,other],path,"genbank")
            records=read_collection(path)
        self.assertTrue(records[0].is_circular)
        self.assertEqual(records[0].features[0].parts,[[30,40],[0,6]])
        self.assertEqual(records[0].features[0].qualifiers["note"],["one","two"])
        self.assertEqual(len(records),2)

    def test_import_limits_and_protein_record_rejection(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/"too_many.fa";path.write_text("".join(f">r{i}\nACGT\n" for i in range(101)))
            with self.assertRaisesRegex(ValueError,"100 records"):read_collection(path)
            path=Path(folder)/"protein.gb"
            SeqIO.write(SeqRecord(Seq("ACGT"),id="protein",annotations={"molecule_type":"protein"}),path,"genbank")
            with self.assertRaisesRegex(ValueError,"Only DNA"):read_collection(path)

    def test_extract_shifts_complete_features_and_primers_without_modifying_source(self):
        source=Sequence(name="source",seq="ACGT"*20,
            features=[Feature(name="complete",start=12,end=30),Feature(name="partial",start=0,end=20)],
            primers=[Primer(name="bound",sequence="ACGT"*3,start=16,end=28)])
        snapshot=source.to_dict()
        product=extract_selection(source,[(10,40)],"product")
        self.assertEqual(product.seq,source.seq[10:40]);self.assertFalse(product.is_circular)
        self.assertEqual([(f.name,f.start,f.end) for f in product.features],[("complete",2,20)])
        self.assertEqual((product.primers[0].start,product.primers[0].end),(6,18))
        self.assertEqual(source.to_dict(),snapshot)
        product.features[0].name="independent"
        self.assertEqual(source.features[0].name,"complete")

    def test_origin_and_spliced_selection_keep_annotation_order(self):
        source=Sequence(seq="ACGT"*10,topology="circular",
            features=[Feature(name="joined",start=0,end=40,parts=[[35,40],[0,7]])],
            primers=[Primer(name="origin",sequence="TACGTACGTACG",start=35,end=47)])
        product=extract_selection(source,[(35,40),(0,7)],"origin")
        self.assertEqual(product.seq,source.seq[35:]+source.seq[:7])
        self.assertEqual(product.features[0].parts,[[0,5],[5,12]])
        self.assertEqual((product.primers[0].start,product.primers[0].end),(0,12))
        rearranged=extract_selection(source,[(0,7),(35,40)],"rearranged")
        self.assertEqual(rearranged.primers,[])
        with self.assertRaises(ValueError):extract_selection(source,[(0,10),(5,15)],"overlap")


class ImportUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_review_selection_limits_and_cancel(self):
        from ui.collection_import_dialog import CollectionImportDialog
        from PySide6.QtCore import Qt
        dialog=CollectionImportDialog([Sequence(name=str(i),seq="ACGT") for i in range(21)])
        self.addCleanup(dialog.close)
        self.assertEqual(len(dialog.selected_sequences()),20)
        dialog.table.item(20,0).setCheckState(Qt.Checked)
        self.assertFalse(dialog.open_button.isEnabled());dialog.accept();self.assertEqual(dialog.result(),0)
        dialog._select(False);self.assertFalse(dialog.open_button.isEnabled())

    def test_import_opens_independent_unsaved_tabs_and_keeps_source(self):
        from ui.main_window import MainWindow
        from PySide6.QtWidgets import QDialog
        window=MainWindow();self.addCleanup(window.deleteLater)
        with TemporaryDirectory() as folder:
            path=Path(folder)/"records.fa";path.write_text(">first\nACGTACGT\n>second\nTTTTCCCC\n")
            original=path.read_bytes();count=window._tabs.count()
            with patch("ui.main_window.QFileDialog.getOpenFileName",return_value=(str(path),"FASTA")), \
                 patch("ui.collection_import_dialog.CollectionImportDialog.exec",return_value=QDialog.Accepted):
                window._import_collection()
            self.assertEqual(window._tabs.count(),count+2)
            for i in range(count,count+2):
                core=window._tabs.widget(i).core
                self.assertIsNone(core.file_path);self.assertTrue(core.dirty)
            self.assertEqual(path.read_bytes(),original)


if __name__=="__main__":unittest.main()
