import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import csv
import json
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from core.project_search import search_project,result_is_current
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.file_io.project import write_project
from core.protein import ProteinRecord,save_protein


class ProjectSearchTests(unittest.TestCase):
    def test_dna_origin_reverse_strand_and_read_only_files(self):
        with TemporaryDirectory() as root:
            a=Path(root)/"circle.gge";b=Path(root)/"reverse.fa"
            write_project(Sequence(name="circle",seq="TGAAAAAA",topology="circular"),a,[])
            b.write_text(">reverse\nAAACATAAA\n")
            before={path:path.read_bytes() for path in (a,b)}
            result=search_project(root,"ATG")
            origin=next(hit for hit in result["hits"] if Path(hit["path"]).resolve()==a.resolve())
            reverse=next(hit for hit in result["hits"] if Path(hit["path"]).resolve()==b.resolve())
            self.assertEqual(origin["ranges"],[[7,8],[0,2]])
            self.assertEqual(reverse["ranges"],[[3,6]]);self.assertEqual(reverse["strand"],-1)
            self.assertTrue(result["complete"])
            for path,content in before.items():self.assertEqual(path.read_bytes(),content)
            self.assertEqual(len(list(Path(root).iterdir())),2)

    def test_feature_primer_sidecar_and_primer_bind_names(self):
        with TemporaryDirectory() as root:
            path=Path(root)/"record.gge";dna="ACGTTGCAAGTCCTGATCGTAGGATCTACGGACCTATGCA"
            sequence=Sequence(name="record",seq=dna,features=[Feature(name="control",type="primer_bind",start=4,end=16)],
                primers=[Primer(name="control",sequence=dna[4:16],start=4,end=16)])
            write_project(sequence,path,[])
            sidecar=Path(str(path)+".primers.json")
            sidecar.write_text(json.dumps({"primers":[Primer(name="external",sequence=dna[20:32],start=20,end=32).to_dict()]}))
            self.assertEqual(len(search_project(root,"CONTROL",mode="primers")["hits"]),1)
            external=search_project(root,"external",mode="primers")["hits"][0]
            self.assertEqual(external["ranges"],[[20,32]])
            self.assertEqual(search_project(root,"control",mode="features")["hits"][0]["annotation"],["feature",0])
            sidecar.write_text('{"primers":[]}')
            self.assertFalse(result_is_current(external))

    def test_collections_and_explicit_protein_formats(self):
        with TemporaryDirectory() as root:
            path=Path(root)/"records.fa";path.write_text(">one\nAAAA\n>two\nGGATGCCC\n")
            result=search_project(root,"ATG")
            hit=next(hit for hit in result["hits"] if hit["strand"]==1)
            self.assertTrue(hit["collection"]);self.assertEqual(hit["record_index"],1)
            save_protein(ProteinRecord(name="peptide",sequence="MAAKMAA"),Path(root)/"protein.ggp")
            protein=search_project(root,"MAA",mode="protein")
            self.assertEqual([hit["ranges"] for hit in protein["hits"]],[[[0,3]],[[4,7]]])
            self.assertEqual(protein["files"],1)

    def test_subfolder_control_and_generated_folder_exclusion(self):
        with TemporaryDirectory() as root:
            for name in ("nested","dist"):
                folder=Path(root)/name;folder.mkdir();(folder/"sequence.fa").write_text(">test\nATGAAA\n")
            result=search_project(root,"ATG",recursive=False);self.assertEqual(result["files"],0)
            result=search_project(root,"ATG");self.assertEqual(result["files"],1)
            self.assertIn("nested",result["hits"][0]["path"])

    def test_signatures_detect_equal_length_edits_even_with_same_timestamp(self):
        with TemporaryDirectory() as root:
            path=Path(root)/"sequence.fa";path.write_text(">test\nAAAA\n")
            hit=search_project(root,"AA")["hits"][0];before=path.stat()
            self.assertFalse(result_is_current(dict(hit,root=str(Path(root)/"other_project"))))
            path.write_text(">test\nCCCC\n");os.utime(path,ns=(before.st_atime_ns,before.st_mtime_ns))
            self.assertFalse(result_is_current(hit))
            path.unlink();self.assertFalse(result_is_current(hit))

    def test_limits_and_invalid_files_are_explicit(self):
        with TemporaryDirectory() as root:
            (Path(root)/"large.fa").write_text(">many\n"+"A"*2000+"\n")
            result=search_project(root,"A")
            self.assertEqual(len(result["hits"]),1000);self.assertTrue(result["truncated"]);self.assertFalse(result["complete"])
            (Path(root)/"bad.dna").write_bytes(b"bad")
            result=search_project(root,"TTTTTT")
            self.assertEqual(result["skipped"],1);self.assertTrue(result["errors"]);self.assertFalse(result["complete"])
            with self.assertRaises(ValueError):search_project(root,"ATG!",mode="dna")
            with self.assertRaises(ValueError):search_project(root,"",mode="features")

    def test_worker_search_serialization(self):
        from smart_tools.analysis_worker import run
        with TemporaryDirectory() as root:
            (Path(root)/"sequence.fa").write_text(">test\nATGAAA\n")
            source=Path(root)/"input.json";output=Path(root)/"output.json"
            source.write_text(json.dumps({"kind":"project_search","args":{"folder":root,"query":"ATG"}}))
            run(str(source),str(output))
            self.assertEqual(json.loads(output.read_text())["result"]["hits"][0]["ranges"],[[0,3]])


class ProjectSearchUiTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def window(self):
        from ui.main_window import MainWindow
        window=MainWindow();self.addCleanup(window.deleteLater);return window

    def test_result_navigation_and_dirty_buffer_guard(self):
        from core.commands import InsertCommand
        with TemporaryDirectory() as root:
            path=Path(root)/"source.gge";write_project(Sequence(seq="ATGAAA",topology="linear"),path,[])
            hit=search_project(root,"ATG")["hits"][0];window=self.window()
            self.assertTrue(window._open_project_hit(hit));self.assertEqual(window.current_viewer().get_selected_range(),(0,3))
            window.core.do(InsertCommand(0,"CCC"));window.current_viewer().select_range(3,4)
            self.assertFalse(window._open_project_hit(hit))
            self.assertEqual(window.current_viewer().get_selected_range(),(3,4))
            self.assertIn("unsaved edits",window._status.currentMessage())

    def test_collection_result_reuse_and_edit_guard(self):
        from core.commands import InsertCommand
        with TemporaryDirectory() as root:
            path=Path(root)/"records.fa";path.write_text(">one\nAAAA\n>two\nGGATGCCC\n")
            hit=next(hit for hit in search_project(root,"ATG")["hits"] if hit["strand"]==1)
            window=self.window();self.assertTrue(window._open_project_hit(hit));count=window._tabs.count()
            self.assertEqual(window.core.sequence.name,"two");self.assertIsNone(window.core.file_path)
            self.assertTrue(window._open_project_hit(hit));self.assertEqual(window._tabs.count(),count)
            window.core.do(InsertCommand(0,"AAA"));self.assertFalse(window._open_project_hit(hit))

    def test_changed_source_is_not_opened_and_feature_result_selects_annotation(self):
        with TemporaryDirectory() as root:
            path=Path(root)/"source.gge"
            sequence=Sequence(seq="ACGT"*10,features=[Feature(name="reporter",start=3,end=18)])
            write_project(sequence,path,[]);hit=search_project(root,"reporter",mode="features")["hits"][0]
            window=self.window();self.assertTrue(window._open_project_hit(hit))
            self.assertIs(window.current_viewer().canvas()._active_feature,window.core.sequence.features[0])
            path.write_text("changed")
            with patch("ui.main_window.QMessageBox.warning") as warning:self.assertFalse(window._open_project_hit(hit))
            warning.assert_called_once()

    def test_sorted_rows_keep_correct_hit_and_csv_export_escapes_formula_labels(self):
        from ui.project_search_dialog import ProjectSearchDialog
        from PySide6.QtCore import Qt
        with TemporaryDirectory() as root:
            for name in ("a","z"):
                write_project(Sequence(name=name,seq="ACGT"*5,features=[Feature(name="=control",start=1,end=8)]),Path(root)/(name+".gge"),[])
            result=search_project(root,"control",mode="features")
            dialog=ProjectSearchDialog(root);self.addCleanup(dialog.deleteLater);dialog.completed(result)
            dialog.table.sortItems(0,Qt.DescendingOrder);received=[];dialog.hit_requested.connect(received.append);dialog.open_row(0)
            self.assertTrue(received[0]["path"].endswith("z.gge"))
            path=Path(root)/"results.csv"
            with patch("ui.project_search_dialog.QFileDialog.getSaveFileName",return_value=(str(path),"CSV (*.csv)")):dialog.export()
            with path.open(encoding="utf-8",newline="") as stream:rows=list(csv.DictReader(stream))
            self.assertEqual(rows[0]["match"],"'=control")
            dialog.query.setText("different");self.assertIsNone(dialog.result);self.assertEqual(dialog.table.rowCount(),0)

    def test_protein_result_uses_independent_workspace_and_respects_unsaved_edits(self):
        from dataclasses import replace
        with TemporaryDirectory() as root:
            path=Path(root)/"protein.ggp";save_protein(ProteinRecord(sequence="MAAKMAA"),path)
            hit=search_project(root,"MAA",mode="protein")["hits"][0];window=self.window()
            self.assertTrue(window._open_project_hit(hit))
            self.assertIsNone(window.core.sequence);self.assertEqual(window._tabs.count(),1)
            workspace=window._protein_windows[0]
            self.assertEqual(workspace.sequence_view.textCursor().selectedText(),"MAA")
            workspace.document.update(replace(workspace.document.record,sequence="MKK"));workspace.refresh()
            self.assertFalse(window._open_project_hit(hit));self.assertEqual(workspace.document.record.sequence,"MKK")
            workspace._close_approved=True;workspace.close()


if __name__=="__main__":unittest.main()
