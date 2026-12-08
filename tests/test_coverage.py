"""Synthetic independent placements, events, limits and responsive job lifecycle."""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import random
import unittest
from core.sequence import COMPLEMENT
from smart_tools.coverage import review_reads


def synthetic(seed=812, length=350):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


class CoverageTests(unittest.TestCase):
    def test_forward_reverse_depth_and_uncovered_intervals(self):
        reference = synthetic()
        result = review_reads(reference, ["f", "r"], [reference[20:140], reference[90:210].translate(COMPLEMENT)[::-1]])
        self.assertEqual([(r["start"], r["end"], r["strand"], r["status"]) for r in result["reads"]], [(21,140,1,"placed"),(91,210,-1,"placed")])
        self.assertEqual(result["depth"], [int(20<=i<140)+int(90<=i<210) for i in range(350)])
        self.assertEqual(result["uncovered"], [[1,20],[211,350]])
        self.assertEqual(result["differences"], [])

    def test_substitution_insertion_deletion_and_unresolved(self):
        ref = synthetic()
        alt = next(b for b in "ACGT" if b != ref[80])
        queries = [ref[30:80]+alt+ref[81:150], ref[30:80]+"AAA"+ref[80:150],
                   ref[30:80]+ref[83:150], ref[30:80]+"N"+ref[81:150]]
        result = review_reads(ref, ["s", "i", "d", "n"], queries)
        by_name = {r["read"]: r for r in result["differences"]}
        self.assertEqual(set(by_name), {"s", "i", "d", "n"})
        self.assertEqual((by_name["s"]["position"], by_name["s"]["kind"], by_name["s"]["observed"]), (81,"substitution",alt))
        self.assertEqual(by_name["i"]["kind"], "insertion after")
        self.assertEqual(by_name["i"]["observed"], "AAA")
        self.assertEqual(by_name["d"]["kind"], "deletion")
        self.assertEqual(by_name["d"]["reference"], ref[80:83])
        self.assertEqual(by_name["n"]["kind"], "unresolved")
        self.assertEqual(result["depth"][80], 2)

    def test_repeated_and_palindromic_placements_excluded(self):
        repeat = synthetic(length=50)
        result = review_reads(repeat+"AAAA"+repeat, ["repeat"], [repeat])
        self.assertEqual(result["covered"], 0)
        self.assertIn("nonunique", result["reads"][0]["status"])
        result = review_reads("TTAACCGGTAG", ["palindrome"], ["AACCGGTT"])
        self.assertEqual(result["covered"], 0)

    def test_random_exact_placements(self):
        for seed in range(20):
            with self.subTest(seed=seed):
                ref = synthetic(seed, 240)
                a, b = 10+seed, 130+seed
                query = ref[a:b]
                if seed%2: query = query.translate(COMPLEMENT)[::-1]
                result = review_reads(ref, ["read"], [query])
                self.assertEqual(result["covered"], b-a)
                self.assertEqual(result["reads"][0]["start"], a+1)
                self.assertEqual(result["differences"], [])

    def test_limits_and_invalid_input(self):
        for ref, names, seqs in [("",["a"],["A"]),("AAAA",[],[]),("AA",["a"],["AAA"]),("ACGT",["a"],["AX"]),("A"*4000,["a"],["A"*4000])]:
            with self.assertRaises(ValueError): review_reads(ref,names,seqs)

    def test_low_identity_reads_are_excluded(self):
        ref = synthetic()
        query = list(ref[30:150])
        for i in range(0,len(query),3): query[i] = next(b for b in "ACGT" if b != query[i])
        result = review_reads(ref,["poor"],["".join(query)],min_identity=90)
        self.assertEqual(result["covered"],0)
        self.assertIn("excluded",result["reads"][0]["status"])


class BackgroundTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app = QApplication.instance() or QApplication([])

    def wait(self, job):
        from PySide6.QtTest import QTest
        for _ in range(200):
            if job.process is None: return
            QTest.qWait(50)
        job.cancel()
        self.fail("Background job did not complete")

    def test_worker_result_errors_cancellation_and_responsiveness(self):
        from ui.analysis_job import AnalysisJob
        from PySide6.QtCore import QTimer
        from PySide6.QtTest import QTest
        job = AnalysisJob()
        results, errors, ticks = [], [], []
        job.succeeded.connect(results.append); job.failed.connect(errors.append)
        timer = QTimer(); timer.timeout.connect(lambda: ticks.append(1)); timer.start(5)
        job.start("msa", names=["a", "b"], sequences=["ACGTACGT", "ACGTTCGT"])
        self.wait(job)
        self.assertEqual(results[0]["rows"], ["ACGTACGT", "ACGTTCGT"])
        self.assertTrue(ticks)
        job.start("pairwise", reference="ACGT", query="!")
        self.wait(job); self.assertTrue(errors)
        job.start("msa", names=["a","b"], sequences=["A"*4000,"A"*4000])
        job.cancel(); QTest.qWait(100)
        self.assertIsNone(job.process)
        self.assertEqual(len(results), 1)
        self.assertIsNone(job._folder)
        timer.stop()

    def test_coverage_ui_render_navigation_and_input_invalidation(self):
        from core.engine import CoreEngine
        from ui.coverage_dialog import CoverageDialog
        core = CoreEngine(); ref = synthetic(); core.new_sequence("synthetic",ref,"linear")
        dialog = CoverageDialog(core)
        dialog.input.setPlainText(">read\n"+ref[20:150])
        dialog.show(); dialog.run(); self.wait(dialog.job)
        self.assertIsNotNone(dialog.result)
        self.assertEqual(dialog.result["covered"],130)
        self.assertFalse(dialog.grab().isNull())
        import csv
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        with tempfile.TemporaryDirectory() as folder:
            path = str(Path(folder)/"coverage.csv")
            with patch("ui.coverage_dialog.QFileDialog.getSaveFileName", return_value=(path,"CSV (*.csv)")):
                dialog.export()
            with open(path,encoding="utf-8-sig",newline="") as stream: rows=list(csv.reader(stream))
            header=rows.index(["Position","Depth"])
            self.assertEqual(rows[header+1:header+351], [[str(i+1),str(int(20<=i<150))] for i in range(350)])
            self.assertIn(["Read","Position","Type","Reference","Observed"],rows)
        positions=[]; dialog.position_requested.connect(positions.append)
        dialog._jump(dialog.read_table,0,2)
        self.assertEqual(positions,[20])
        dialog.input.append("A")
        self.assertIsNone(dialog.result)
        dialog.run(); dialog.close()
        self.assertIsNone(dialog.job.process)

    def test_msa_pagination_preserves_full_export(self):
        from ui.msa_dialog import MSADialog
        from smart_tools.msa import summarize
        from dataclasses import asdict
        dialog = MSADialog()
        result = summarize(["a","b"],["ACGT"*250,"ACGT"*250])
        dialog.completed(asdict(result))
        self.assertEqual(dialog.page.maximum(),3)
        self.assertIn("Columns 1–80",dialog.output.toPlainText())
        dialog.page.setValue(3)
        self.assertIn("Columns 801–880",dialog.output.toPlainText())
        self.assertNotIn("Columns 1–80",dialog.output.toPlainText())
        self.assertEqual(dialog.result.rows,result.rows)
        dialog.close()


if __name__ == "__main__": unittest.main()
