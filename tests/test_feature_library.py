"""Exact library detection, circular/strand coordinates and undoable review."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import unittest
import tempfile
from pathlib import Path
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from core.feature_library import FeatureLibrary,template_from_feature

DNA="ACGATTCAGGCTAACGTGCA"


class LibraryTests(unittest.TestCase):
    def library(self):
        return FeatureLibrary([dict(name="synthetic",sequence=DNA,type="gene",qualifiers={"note":["one","two"]},color="#123456")])

    def test_both_strands_and_metadata_without_duplicate_existing_annotations(self):
        library=self.library();reverse=DNA.translate(COMPLEMENT)[::-1]
        sequence=Sequence(seq="AAA"+DNA+"CCC"+reverse+"TTT")
        hits=library.detect(sequence)
        self.assertEqual([(f.start,f.end,f.strand) for f in hits],[(3,23,1),(26,46,-1)])
        self.assertEqual(hits[0].qualifiers["note"],["one","two"])
        self.assertEqual(hits[0].qualifiers["gge_match_identity"],"1.000000")
        self.assertEqual(hits[0].qualifiers["gge_match_coverage"],"1.000000")
        sequence.features=hits
        self.assertEqual(library.detect(sequence),[])
        hits[0].qualifiers["note"].append("changed")
        self.assertEqual(library.templates[0]["qualifiers"]["note"],["one","two"])

    def test_circular_origin_match_and_template_roundtrip(self):
        sequence=Sequence(seq=DNA[8:]+"CCCCCC"+DNA[:8],topology="circular")
        hits=self.library().detect(sequence)
        self.assertEqual(len(hits),1)
        self.assertEqual(hits[0].parts,[[18,26],[0,12]])
        self.assertEqual(template_from_feature(sequence,hits[0])["sequence"],DNA)
        sequence.topology="linear"
        self.assertEqual(self.library().detect(sequence),[])

    def test_reverse_template_extraction_and_discontinuous_rejection(self):
        sequence=Sequence(seq="AAA"+DNA.translate(COMPLEMENT)[::-1]+"CCC")
        template=template_from_feature(sequence,Feature(name="rev",start=3,end=23,strand=-1))
        self.assertEqual(template["sequence"],DNA)
        with self.assertRaises(ValueError):template_from_feature(sequence,Feature(parts=[[0,7],[12,22]],start=0,end=22))

    def test_atomic_save_load_and_validation(self):
        from unittest.mock import patch
        library=self.library()
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/"features.ggefeatures";library.save(path)
            self.assertEqual(FeatureLibrary.load(path).templates,library.templates)
            content=path.read_bytes()
            with patch("core.feature_library.os.replace",side_effect=OSError("simulated save failure")):
                with self.assertRaises(OSError):library.save(path)
            self.assertEqual(path.read_bytes(),content)
            self.assertEqual(len(list(Path(folder).iterdir())),1)
        self.assertFalse(library.add(library.templates[0]))
        for data in [dict(name="bad",sequence="ACGT"),dict(name="bad",sequence="N"*20),dict(name="",sequence=DNA),dict(name="bad",sequence=DNA,color=[])]:
            with self.assertRaises(ValueError):library.add(data)

    def test_limits_and_palindrome_duplicate_suppression(self):
        with self.assertRaises(ValueError):self.library().detect(Sequence(seq="A"*200001))
        library=FeatureLibrary([dict(name="repeat",sequence="A"*15)])
        with self.assertRaises(ValueError):library.detect(Sequence(seq="A"*6000))
        palindrome="ACGTACGTACGTACGT"
        matches=FeatureLibrary([dict(name="palindrome",sequence=palindrome)]).detect(Sequence(seq=palindrome,topology="linear"))
        self.assertEqual(len(matches),1)

    def test_batch_annotation_undo_and_redo(self):
        from core.engine import CoreEngine
        core=CoreEngine();core.new_sequence("synthetic","AAA"+DNA+"CCC"+DNA,"linear")
        hits=self.library().detect(core.sequence)
        self.assertEqual(core.add_features(hits),2)
        core.undo();self.assertEqual(core.sequence.features,[])
        core.redo();self.assertEqual(len(core.sequence.features),2)
        self.assertEqual(core.add_features(hits),0)


class LibraryUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_background_detection_review_and_edit_invalidation(self):
        from core.engine import CoreEngine
        from core.commands import InsertCommand
        from ui.feature_library_dialog import FeatureLibraryDialog
        from PySide6.QtTest import QTest
        core=CoreEngine();core.new_sequence("source",DNA,"linear")
        core.add_feature(Feature(name="synthetic",start=0,end=20,type="gene"))
        dialog=FeatureLibraryDialog(core,FeatureLibrary());dialog.import_features()
        self.assertEqual(len(dialog.library.templates),1)
        core.new_sequence("target","AAA"+DNA,"linear")
        dialog.detect()
        for _ in range(200):
            if dialog.job.process is None:break
            QTest.qWait(50)
        self.assertEqual(len(dialog.results),1,dialog.status.text())
        dialog.show();self.app.processEvents();self.assertFalse(dialog.grab().isNull())
        positions=[];dialog.position_requested.connect(positions.append);dialog.jump(0,0)
        self.assertEqual(positions,[3])
        dialog.apply();self.assertEqual(len(core.sequence.features),1)
        core.undo();self.assertEqual(core.sequence.features,[])
        dialog.detect();core.do(InsertCommand(0,"A"))
        self.assertIsNone(dialog.job.process);self.assertEqual(dialog.results,[])
        dialog.close()


if __name__=="__main__":unittest.main()
