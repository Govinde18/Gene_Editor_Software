import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import unittest
import tempfile
from pathlib import Path
from unittest.mock import patch
from core.engine import CoreEngine
from core.sequence import Sequence, normalize_dna
from core.features import Feature
from core.commands import InsertCommand, DeleteCommand
from core.primers import Primer
from core.file_io.fasta_parser import parse_fasta_text
from smart_tools.alignment import align_dna

class WorkbenchTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.folder = Path(self.tmp.name)
        self.core = CoreEngine()
        self.core.new_sequence("test", "ACGTACGT", "linear")

    def test_strict_dna(self):
        self.assertEqual(normalize_dna("acgt \n RYSW"), "ACGTRYSW")
        with self.assertRaises(ValueError): normalize_dna("ACGT!123")
        with self.assertRaises(ValueError): InsertCommand(0, "ACGT!")

    def test_fasta(self):
        self.assertEqual(parse_fasta_text(">a desc\nACGTRYSW").seq, "ACGTRYSW")
        for value in [">a\nACGT\n>b\nAAAA", ">a", ">a\nACGT!"]:
            with self.assertRaises(ValueError): parse_fasta_text(value)

    def test_empty_sequence_undo(self):
        self.core.do(DeleteCommand(0, 8))
        self.assertEqual(self.core.seq_str, "")
        self.core.do(InsertCommand(0, "TT"))
        self.assertEqual(self.core.seq_str, "TT")
        self.core.undo(); self.core.undo()
        self.assertEqual(self.core.seq_str, "ACGTACGT")

    def test_saved_edit_is_separate_undo_step(self):
        self.core.do(InsertCommand(0, "A"))
        self.core.save(str(self.folder / "test.gge"))
        self.core.do(InsertCommand(1, "T"))
        self.core.undo()
        self.assertEqual(self.core.seq_str, "AACGTACGT")

    def test_metadata_undo(self):
        self.core.update_metadata("new", "description", "notes", "source")
        self.assertEqual(self.core.sequence.comments, "notes")
        self.core.undo()
        self.assertEqual(self.core.sequence.name, "test")
        self.core.redo()
        self.assertEqual(self.core.sequence.name, "new")

    def test_annotations_and_topology_undo(self):
        self.core.add_feature(Feature(name="f", start=1, end=4))
        self.core.add_primer(Primer(name="p", sequence="ACGTACGT"))
        self.core.set_topology("circular")
        self.core.undo(); self.assertEqual(self.core.sequence.topology, "linear")
        self.core.undo(); self.assertEqual(self.core.sequence.primers, [])
        self.core.undo(); self.assertEqual(self.core.sequence.features, [])
        self.core.redo(); self.assertEqual(len(self.core.sequence.features), 1)

    def test_project_roundtrip_and_history(self):
        self.core.add_feature(Feature(name="compound", start=0, end=8, parts=[[0,2],[6,8]]))
        self.core.update_metadata("project", "description", "notes", "source")
        path = str(self.folder / "test.gge")
        self.core.save(path)
        other = CoreEngine(); other.load_file(path)
        self.assertEqual(other.sequence.to_dict(), self.core.sequence.to_dict())
        self.assertGreater(len(other.history), 2)
        self.assertFalse(other.dirty)
        self.assertFalse(other.can_undo)  # loaded audit records are read-only

    def test_atomic_save_failure(self):
        path = self.folder / "test.gge"
        path.write_text("existing", encoding="utf-8")
        with patch("core.file_io.project.write_project", side_effect=OSError("disk full")):
            with self.assertRaises(OSError): self.core.save(str(path))
        self.assertEqual(path.read_text(encoding="utf-8"), "existing")
        self.assertTrue(self.core.dirty)
        self.assertEqual(list(self.folder.glob(".gge-save-*")), [])

    def test_compound_genbank_roundtrip(self):
        self.core.add_feature(Feature(name="compound", start=0, end=8, strand=-1,
                                     parts=[[6,8],[0,2]], qualifiers={"note": ["one", "two"]}))
        path = str(self.folder / "test.gb")
        self.core.save(path)
        other = CoreEngine(); other.load_file(path)
        self.assertEqual(other.seq_str, self.core.seq_str)
        self.assertEqual(other.sequence.features[0].parts, [[6,8],[0,2]])
        self.assertEqual(other.sequence.features[0].qualifiers["note"], ["one", "two"])
        other.do(InsertCommand(3, "AA"))
        self.assertEqual(other.sequence.features[0].parts, [[8,10],[0,2]])

    def test_dna_independent_reader(self):
        from Bio import SeqIO
        self.core.add_feature(Feature(name="f", start=1, end=5))
        path = str(self.folder / "test.dna")
        self.core.save(path)
        record = SeqIO.read(path, "snapgene")
        self.assertEqual(str(record.seq), self.core.seq_str)
        self.assertEqual(int(record.features[0].location.start), 1)

    def test_truncated_dna(self):
        from core.file_io.snapgene_parser import decode_snapgene
        from core.file_io.snapgene_writer import encode_snapgene
        data = encode_snapgene(self.core.sequence)
        for invalid in [b"random", data[:-3]]:
            with self.assertRaises(ValueError): decode_snapgene(invalid)

    def test_search_overlaps_strands_and_origin(self):
        seq = Sequence(seq="AAAAC", topology="circular")
        self.assertEqual(seq.find_pattern("AAA"), [(0,3,1),(1,4,1)])
        self.assertIn((4,7,1), seq.find_pattern("CAA"))
        self.assertEqual(seq.find_pattern(""), [])
        self.assertEqual(seq.find_pattern("AAAAAAA"), [])
        self.assertIn((0,4,-1), Sequence(seq="GGTT").find_pattern("AACC", True))

    def test_alignment_mismatch_and_reverse(self):
        result = align_dna("ACGTACGT", "ACGTTCGT", both_strands=False)
        self.assertEqual((result.matches, result.mismatches, result.gaps), (7,1,0))
        result = align_dna("AACCGTTA", "TAACGGTT")
        self.assertEqual(result.strand, -1)
        self.assertEqual(result.identity, 100)
        with self.assertRaises(ValueError): align_dna("A"*6000, "A"*6000)

    def test_empty_native_roundtrip(self):
        self.core.do(DeleteCommand(0,8))
        for ext in ["gge", "dna", "gb"]:
            path = str(self.folder / ("empty." + ext))
            self.core.save(path)
            other = CoreEngine(); other.load_file(path)
            self.assertEqual(other.seq_str, "")

class InterfaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app = QApplication.instance() or QApplication([])

    def test_welcome_views_and_empty_typing(self):
        from ui.main_window import MainWindow, NAV_SEQ, NAV_NOTES, NAV_ALIGN
        from PySide6.QtTest import QTest
        window = MainWindow()
        window.show()
        tab = window.current_tab()
        self.assertFalse(tab._welcome.isHidden())
        tab.core.new_sequence("blank", "", "linear")
        tab.set_nav(NAV_SEQ)
        tab.seq_viewer.toggle_edit_mode()
        QTest.keyClicks(tab.seq_viewer.canvas(), "ATGC")
        self.assertEqual(tab.core.seq_str, "ATGC")
        window._focus_find()
        self.assertEqual(tab.nav_index(), NAV_SEQ)
        tab.set_nav(NAV_NOTES)
        self.assertEqual(tab.notes_panel.name.text(), "blank")
        tab.set_nav(NAV_ALIGN)
        tab.alignment_panel.query.setPlainText("ATGC")
        tab.alignment_panel.run()
        for _ in range(160):
            if tab.alignment_panel.job.process is None: break
            QTest.qWait(50)
        self.assertIn("100.00%", tab.alignment_panel.summary.text())
        tab.core._set_dirty(False)
        window.close()

if __name__ == "__main__": unittest.main()
