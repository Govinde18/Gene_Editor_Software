"""Synthetic PCR-tail assemblies and staged cloning interaction checks."""
import os
os.environ.setdefault("QT_QPA_PLATFORM","offscreen")
import random
import unittest
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from cloning.gibson_plan import plan_gibson


def dna(seed,length):
    rng=random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


class GibsonPlanTests(unittest.TestCase):
    def test_ordered_pcr_products_reconstruct_predicted_circular_clone(self):
        vector=Sequence(name="synthetic",seq=dna(11,400),topology="circular")
        inserts=[("one",dna(12,90)),("two",dna(13,120)),("three",dna(14,110))]
        for a,b in [(0,0),(1,1),(199,199),(399,399),(60,130)]:
            with self.subTest(region=(a,b)):
                plan=plan_gibson(vector,inserts,a,b,overlap=20)
                expected=vector.seq[:a]+"".join(s for _,s in inserts)+vector.seq[b:]
                self.assertEqual(plan.product.seq,expected)
                assembled=vector.seq[b:]+vector.seq[:a]
                for i,pcr in enumerate(plan.pcr_products):
                    shared=20 if i==0 else 40
                    self.assertEqual(assembled[-shared:],pcr[:shared])
                    assembled+=pcr[shared:]
                self.assertEqual(assembled[-20:],assembled[:20])
                assembled=assembled[:-20]
                self.assertEqual(len(assembled),len(expected))
                self.assertIn(expected,assembled*2)
                self.assertEqual(len(plan.primers),6)
                # Binding portions match their oriented templates on both strands.
                for i,(_,template) in enumerate(inserts):
                    forward,reverse=plan.primers[2*i:2*i+2]
                    self.assertTrue(template.startswith(forward.annealing_region))
                    self.assertTrue(template.endswith(reverse.annealing_region.translate(COMPLEMENT)[::-1]))

    def test_natural_shared_template_ends_are_not_silently_removed(self):
        vector=Sequence(name="synthetic",seq=dna(1,200),topology="circular")
        shared=dna(4,20);one=dna(5,60)+shared;two=shared+dna(6,60)
        plan=plan_gibson(vector,[("one",one),("two",two)],80)
        self.assertEqual(plan.product.seq,vector.seq[:80]+one+two+vector.seq[80:])

    def test_features_and_compound_parts_map_around_replacement(self):
        vector=Sequence(seq=dna(3,300),topology="circular",features=[
            Feature(name="left",start=5,end=20),Feature(name="right",start=200,end=240),
            Feature(name="disrupted",start=40,end=130),
            Feature(name="compound",start=5,end=240,parts=[[5,20],[200,240]])])
        plan=plan_gibson(vector,[("insert",dna(4,100))],50,100)
        by_name={f.name:f for f in plan.product.features}
        self.assertEqual((by_name["right"].start,by_name["right"].end),(250,290))
        self.assertEqual(by_name["compound"].parts,[[5,20],[250,290]])
        self.assertNotIn("disrupted",by_name)
        self.assertEqual(vector.features[1].start,200)

    def test_bounds_ambiguity_and_linear_vector_are_rejected(self):
        vector=Sequence(seq=dna(1,200),topology="circular")
        for kwargs,inserts in [({"start":201},[("i",dna(2,80))]),({"start":0},[]),
             ({"start":0},[("i","N"*80)]),({"start":0,"min_anneal":35,"max_anneal":20},[("i",dna(2,80))]),
             ({"start":0,"end":200},[("i",dna(2,80))])]:
            with self.assertRaises(ValueError):plan_gibson(vector,inserts,**kwargs)
        vector.topology="linear"
        with self.assertRaises(ValueError):plan_gibson(vector,[("i",dna(2,80))],0)

    def test_annealing_search_includes_maximum_length(self):
        from cloning.gibson import GibsonAssembly
        engine=GibsonAssembly();seq="AT"*30
        self.assertEqual(len(engine._extend_for_tm(seq,0,90,18,30)),30)
        self.assertEqual(len(engine._extend_for_tm_rc(seq,90,18,30)),30)

    def test_golden_gate_annotations_cover_origin_spanning_fragment(self):
        from cloning.golden_gate import GoldenGateAssembly
        make=lambda a,b,c:"GGTCTCA"+a+b+c+"AGAGACC"
        result=GoldenGateAssembly().simulate([("one",make("AATG","CCGCGT","GCTT")),("two",make("GCTT","AGTCGA","AATG"))])
        product=result.to_sequence()
        self.assertEqual(len(product.features),2)
        for feature,fragment in zip(product.features,result.fragments):
            observed="".join(product.seq[a:b] for a,b in feature.parts or [(feature.start,feature.end)])
            self.assertEqual(observed,fragment.insert)
        failed=GoldenGateAssembly().simulate([("bad","ACGT")])
        with self.assertRaises(ValueError):failed.to_sequence()


class CloningWorkflowTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def panel(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        core=CoreEngine();core.new_sequence("synthetic",dna(11,400),"circular")
        panel=CloningPanel(core);panel.refresh();panel.resize(1150,760)
        self.addCleanup(panel.close)
        return core,panel

    def test_steps_preview_assemble_and_stale_result_invalidation(self):
        core,panel=self.panel();g=panel._gibson
        self.assertEqual([g._workflow.tabs.tabText(i) for i in range(3)],["Vector","Fragment","Product"])
        g._insert.text.setPlainText(dna(12,100))
        emitted=[];g.product_ready.disconnect();g.product_ready.connect(lambda *args:emitted.append(args))
        g._workflow.preview()
        self.assertEqual(emitted,[])
        self.assertTrue(g._workflow.assemble_button.isEnabled())
        self.assertEqual(g._workflow.junctions.rowCount(),2)
        g._workflow.name.setText("chosen_product")
        g._workflow.assemble()
        self.assertEqual(emitted[0][0].name,"chosen_product")
        self.assertEqual(len(emitted[0][0]),500)
        self.assertEqual(core.seq_len,400)
        g._overlap.setValue(21)
        self.assertFalse(g._workflow.assemble_button.isEnabled())
        self.assertIsNone(g._last)
        self.assertFalse(g._primer_add.isEnabled())

    def test_multiple_fragments_reorder_region_orientation_and_browse(self):
        core,panel=self.panel();g=panel._gibson
        one,two=dna(12,100),dna(13,110)
        g._insert.text.setPlainText(one)
        g._inserts.add();g._insert.text.setPlainText(two)
        g._insert.start.setValue(11);g._insert.end.setValue(100);g._insert.orientation.setCurrentIndex(1)
        oriented=two[10:100].translate(COMPLEMENT)[::-1]
        self.assertEqual(g._inserts.fragments(),[("Insert 1",one),("Insert 2",oriented)])
        g._inserts.move(-1)
        self.assertEqual([seq for _,seq in g._inserts.fragments()],[oriented,one])
        g._workflow.preview();self.assertTrue(g._workflow.assemble_button.isEnabled())
        g._inserts.list.setCurrentRow(1)
        self.assertTrue(g._workflow.assemble_button.isEnabled())
        self.assertEqual(g._workflow._product.seq,oriented+one+core.seq_str)

    def test_fasta_multiple_records_are_rejected_and_golden_gate_edits_clear_product(self):
        _,panel=self.panel();g=panel._gibson
        g._insert.text.setPlainText(">one\nACGT\n>two\nACGT")
        g._workflow.preview();self.assertFalse(g._workflow.assemble_button.isEnabled())
        gg=panel._gg
        from PySide6.QtWidgets import QTableWidgetItem
        seq="GGTCTCAAATGCCGCGTAATGAGAGACC"
        gg._add_row();gg._table.setItem(0,1,QTableWidgetItem(seq));gg._workflow.preview()
        self.assertTrue(gg._workflow.assemble_button.isEnabled(),gg._result.toPlainText())
        gg._table.item(0,1).setText("ACGT")
        self.assertFalse(gg._workflow.assemble_button.isEnabled());self.assertIsNone(gg._last)

    def test_render_all_methods_and_restore_action_dialog(self):
        from ui.main_window import MainWindow
        from unittest.mock import patch
        from PySide6.QtWidgets import QDialog
        window=MainWindow();window.core.new_sequence("synthetic",dna(11,400),"circular")
        window.show();self.app.processEvents()
        panel=window.current_tab().cloning_panel
        def inspect_dialog(dialog):
            dialog.show();self.app.processEvents()
            self.assertFalse(panel._gibson.isHidden())
            self.assertTrue(panel._gibson._workflow.tabs.isVisible())
            dialog.hide();return 0
        with patch.object(QDialog,"exec",new=inspect_dialog):window._show_cloning_tool(0)
        self.assertIs(panel._tabs.widget(0),panel._gibson)
        for tool in (panel._gibson,panel._re,panel._ta,panel._gg):
            tool.resize(1100,720);tool.show();self.app.processEvents()
            self.assertFalse(tool.grab().isNull())
        window.core._set_dirty(False);window.close()

    def test_oriented_donor_annotations_and_single_click_assembly(self):
        core,panel=self.panel();g=panel._gibson
        donor=Sequence(name="donor",seq=dna(31,120),features=[Feature(name="donor_feature",start=20,end=40,strand=1)])
        g._insert.text.setPlainText(donor.seq);g._insert._source_sequence=donor
        g._workflow.refresh_sources()
        self.assertIs(g._workflow.fragment_map.sequence,donor)
        g._workflow.fragment_map.feature_clicked.emit(donor.features[0])
        self.assertEqual((g._insert.start.value(),g._insert.end.value()),(21,40))
        g._insert.start.setValue(11);g._insert.end.setValue(100);g._insert.orientation.setCurrentIndex(1)
        products=[];panel.open_sequence.connect(products.append)
        g._workflow.preview();g._workflow.assemble()
        self.assertEqual(len(products),1)
        feature=next(f for f in products[0].features if f.name=="donor_feature")
        self.assertEqual((feature.start,feature.end,feature.strand),(60,80,-1))
        self.assertIn("PCR-tail",products[0].comments)

    def test_renamed_primers_export_and_provenance(self):
        import tempfile
        from pathlib import Path
        from unittest.mock import patch
        _,panel=self.panel();g=panel._gibson
        g._insert.text.setPlainText(dna(3,100));g._workflow.preview()
        g._primers.item(0,0).setText("Custom_Forward")
        self.assertEqual(g._designed[0].name,"Custom_Forward")
        self.assertIn("Custom_Forward",g._workflow._report)
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/"primers.fasta")
            with patch("PySide6.QtWidgets.QFileDialog.getSaveFileName",return_value=(path,"FASTA (*.fasta)")):g._export_primers()
            from Bio import SeqIO
            with open(path,encoding="utf-8") as stream:exported=list(SeqIO.parse(stream,"fasta"))
            self.assertEqual(exported[0].id,"Custom_Forward")
            self.assertEqual(str(exported[0].seq),g._designed[0].sequence)


if __name__=="__main__":unittest.main()
