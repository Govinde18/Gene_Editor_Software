"""Synthetic/reference-only checks. No user research sequences are loaded."""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import unittest
import random
from pathlib import Path
from Bio import Restriction
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from core.chromatogram import load_chromatogram, from_abi_record, trim_calls
from core.sequence import Sequence
from core.engine import CoreEngine
from restriction.digest import find_sites, RestrictionDigestEngine
from cloning.golden_gate import GoldenGateAssembly
from cloning.gibson import GibsonAssembly
from smart_tools.msa import align_multiple, parse_sequences
from primer_design.tm_calculator import tm_nearest_neighbor

class BiologyReferenceTests(unittest.TestCase):
    def test_restriction_cuts_and_fragment_conservation(self):
        rng=random.Random(481)
        names=["EcoRI","BamHI","HindIII","SmaI","PstI","BsaI","BsmBI","BbsI","SapI","BglII","KpnI","XhoI","NotI"]
        for name in names:
            enzyme=getattr(Restriction,name)
            for rotation in [0,1,3,7,13]:
                dna="".join(rng.choice("ACGT") for _ in range(40))+enzyme.site+"".join(rng.choice("ACGT") for _ in range(40))
                if rotation:dna=dna[-rotation:]+dna[:-rotation]
                for circular in [False,True]:
                    with self.subTest(enzyme=name,rotation=rotation,circular=circular):
                        sites=find_sites(dna,name,circular)
                        expected=sorted({(cut-1)%len(dna) for cut in enzyme.search(Seq(dna),linear=not circular)})
                        self.assertEqual(sorted({site.cut_top for site in sites}),expected)
                        core=CoreEngine();core.set_sequence(Sequence(seq=dna,topology="circular" if circular else "linear"))
                        digest=RestrictionDigestEngine(core).digest([name])
                        self.assertEqual(sum(digest.fragment_sizes),len(dna))
                        self.assertEqual(sorted(digest.fragment_sizes),sorted(map(len,enzyme.catalyse(Seq(dna),linear=not circular))))

    def test_origin_spanning_overhang(self):
        dna="GAATTC"+"ACGT"*20
        # Rotate EcoRI's AATT overhang across index zero.
        dna=dna[3:]+dna[:3]
        core=CoreEngine();core.set_sequence(Sequence(seq=dna,topology="circular"))
        result=RestrictionDigestEngine(core).digest(["EcoRI"])
        self.assertEqual(len(result.fragments),1)
        self.assertEqual(result.cut_sites[0].overhang_len,4)
        self.assertEqual(result.fragments[0].left_overhang,"AATT")
        self.assertEqual(result.fragments[0].right_overhang,"AATT")

    def test_reference_tm(self):
        # Biopython tutorial's sequence and documented Owczarzy salt correction 7.
        dna="CGTTCCAAAGATGTGGGCATGAGCTTAC"
        self.assertAlmostEqual(tm_nearest_neighbor(dna,primer_conc=50e-9,mg_conc=0,dntp_conc=0),59.8,places=1)
        from Bio.SeqUtils import MeltingTemp as mt
        for sodium,magnesium,dntp in [(.05,0,0),(.05,.0015,.0006),(.01,.003,.0008)]:
            expected=mt.Tm_NN(dna,nn_table=mt.DNA_NN3,dnac1=250,dnac2=250,Na=sodium*1000,Mg=magnesium*1000,dNTPs=dntp*1000,saltcorr=7)
            self.assertAlmostEqual(tm_nearest_neighbor(dna,na_conc=sodium,mg_conc=magnesium,dntp_conc=dntp),round(expected,1))
        with self.assertRaises(ValueError):tm_nearest_neighbor("ACGTNACGT")
        with self.assertRaises(ValueError):tm_nearest_neighbor(dna,primer_conc=0)

    @staticmethod
    def gg_fragment(left,payload,right):
        return "GGTCTCA"+left+payload+right+"AGAGACC"

    def test_golden_gate_exact_junctions_and_closure(self):
        make=self.gg_fragment
        result=GoldenGateAssembly().simulate([("one",make("AATG","CCGCGT","GCTT")),("two",make("GCTT","AGTCGA","AATG"))])
        self.assertTrue(result.success,result.issues)
        self.assertEqual(result.assembled_sequence,"AATGCCGCGTGCTTAGTCGA")
        single=GoldenGateAssembly().simulate([("one",make("AATG","CCGCGT","AATG"))])
        self.assertTrue(single.success,single.issues)
        self.assertEqual(single.assembled_sequence,"AATGCCGCGT")
        linear=GoldenGateAssembly().simulate([("one",make("AATG","CCGCGT","GCTT")),("two",make("GCTT","AGTCGA","AATG"))],False)
        self.assertEqual(linear.assembled_sequence,"AATGCCGCGTGCTTAGTCGAAATG")

    def test_golden_gate_rejects_invalid_design(self):
        make=self.gg_fragment
        mismatch=GoldenGateAssembly().simulate([("one",make("AATG","CCGCGT","GCTT")),("two",make("GGGG","AGTCGA","AATG"))])
        self.assertFalse(mismatch.success)
        extra=GoldenGateAssembly().simulate([("one",make("AATG","GGTCTCACCGCGT","AATG"))])
        self.assertFalse(extra.success)
        missing=GoldenGateAssembly().simulate([("one","ACGT"*20)])
        self.assertFalse(missing.success)

    def test_gibson_synthetic_product_and_primer_tails(self):
        rng=random.Random(44)
        vector="".join(rng.choice("ACGT") for _ in range(300))
        insert="".join(rng.choice("ACGT") for _ in range(90))
        for pos in [0,1,150,299]:
            result=GibsonAssembly().clone_into_vector(vector,"synthetic",[],pos,[("insert",insert)],overlap_len=20)
            product=vector[:pos]+insert+vector[pos:]
            self.assertEqual(len(result.assembled_sequence),len(product))
            self.assertIn(product,(result.assembled_sequence*2))  # circular rotation equivalence
            for fragment in result.fragments:
                self.assertTrue(fragment.fwd_primer.sequence.endswith(fragment.fwd_primer.annealing_region))
                self.assertEqual(len(fragment.fwd_primer.overlap_region),20)

class TraceAndAlignmentTests(unittest.TestCase):
    def test_real_ab1_fixture(self):
        trace=load_chromatogram(str(Path(__file__).parent/"fixtures/310.ab1"))
        self.assertEqual(len(trace.sequence),868)
        self.assertEqual(len(trace.peaks),868)
        self.assertEqual(len(trace.qualities),868)
        self.assertEqual(set(trace.channels),set("ACGT"))
        # This public reference file reports Q0 for every called base.
        self.assertEqual(max(trace.qualities),0)
        with self.assertRaises(ValueError):trim_calls(trace,20)

    def test_trace_channel_order_and_reject_bad_peaks(self):
        record=SeqRecord(Seq("AC"),id="synthetic")
        record.annotations["abif_raw"]={"FWO_1":b"TCGA","PLOC2":[1,3],"DATA9":[1]*5,"DATA10":[2]*5,"DATA11":[3]*5,"DATA12":[4]*5}
        record.letter_annotations["phred_quality"]=[10,30]
        trace=from_abi_record(record)
        self.assertEqual(trace.channels["T"],[1]*5)
        self.assertEqual(trace.channels["A"],[4]*5)
        self.assertEqual(trim_calls(trace,20),(1,2))
        record.annotations["abif_raw"]["PLOC2"]=[1,20]
        with self.assertRaises(ValueError):from_abi_record(record)

    def test_msa_preserves_sequences_and_gap_columns(self):
        sequences=["ACGTCAGTACGT","ACGTCCAGTACGT","ACGTAGTACGT","ACGTCAGTTCGT"]
        result=align_multiple(["ref","insertion","deletion","substitution"],sequences)
        self.assertEqual(len(set(map(len,result.rows))),1)
        self.assertEqual([row.replace("-","") for row in result.rows],sequences)
        self.assertIn("-",result.rows[0])
        self.assertIn("-",result.rows[2])
        self.assertEqual(len(result.consensus),len(result.rows[0]))
        self.assertEqual(result.fasta().count(">"),4)
        names,seqs=parse_sequences(">ref\nACGT\n>test\nACGTT")
        self.assertEqual(seqs,["ACGT","ACGTT"])
        with self.assertRaises(ValueError):align_multiple(["a","b"],["A"*20001,"A"])

class LayoutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_dense_map_label_layout_bounds_and_collisions(self):
        from ui.map_widget import MapWidget
        from restriction.digest import CutSite
        widget=MapWidget();widget.resize(900,650);widget.show()
        widget.set_sequence(Sequence(seq="ACGT"*1000))
        widget.set_enzyme_sites([CutSite("Enzyme"+str(i),i,i,i+4,1) for i in range(120)])
        self.app.processEvents();widget.canvas.grab()
        rects=widget.canvas._placed_label_rects
        self.assertTrue(rects)
        for i,rect in enumerate(rects):
            self.assertGreaterEqual(rect.top(),0)
            self.assertLessEqual(rect.bottom(),widget.canvas.height())
            self.assertFalse(any(rect.intersects(other) for other in rects[i+1:]))
        self.assertGreater(widget.canvas._hidden_label_count,0)
        widget._set_view_mode("linear");self.app.processEvents();widget.canvas.grab()
        rects=widget.canvas._linear_label_rects
        self.assertFalse(any(a.intersects(b) for i,a in enumerate(rects) for b in rects[i+1:]))
        widget.close()

    def test_sequence_width_resize_and_selection(self):
        from ui.sequence_viewer import SequenceViewer
        viewer=SequenceViewer();viewer.resize(700,500);viewer.set_sequence(Sequence(seq="ACGT"*500));viewer.show();self.app.processEvents()
        canvas=viewer.canvas();small=canvas._bases_per_line
        canvas.select_range(117,144)
        viewer.resize(1400,500);self.app.processEvents()
        self.assertGreater(canvas._bases_per_line,small)
        self.assertEqual(canvas.selection(),(117,144))
        self.assertLess(canvas._line_width()-canvas.viewport().width(),30)
        viewer.close()

    def test_chromatogram_render_and_reverse_complement(self):
        from ui.chromatogram_dialog import ChromatogramDialog
        dialog=ChromatogramDialog();trace=load_chromatogram(str(Path(__file__).parent/"fixtures/310.ab1"))
        dialog.set_trace(trace);dialog.show();self.app.processEvents()
        self.assertFalse(dialog.canvas.viewport().grab().isNull())
        dialog.reverse();dialog.reverse()
        self.assertEqual(dialog.trace.sequence,trace.sequence)
        self.assertEqual(dialog.trace.channels,trace.channels)
        self.assertEqual(dialog.trace.peaks,trace.peaks)
        dialog.close()

    def test_ambiguous_primer_analysis_reports_explicit_variant_pool(self):
        from ui.primer_panel import PrimerPanel
        core=CoreEngine();core.new_sequence("synthetic","N"*500,"linear")
        panel=PrimerPanel(core)
        panel.analyze._s1.setText("ACGTNACGTN")
        panel.analyze._analyze()
        report=panel.analyze._out.toPlainText()
        self.assertIn("16 variants",report)
        self.assertIn("annealing Tm",report)
        self.assertIn("Primer3 thermodynamic",report)
        panel.close()

    def test_sequence_primer_and_enzyme_tracks_render(self):
        from ui.sequence_viewer import SequenceViewer
        from core.primers import Primer
        from restriction.digest import CutSite
        viewer=SequenceViewer();viewer.resize(1100,600)
        seq=Sequence(seq="ACGT"*100,primers=[Primer("one","ACGT"*5,0,20),Primer("two","ACGT"*5,5,25),Primer("reverse","ACGT"*5,10,30,-1)])
        viewer.set_sequence(seq)
        viewer.set_enzyme_sites([CutSite("test"+str(i),i,i,i+4,1) for i in range(10)])
        viewer.show();self.app.processEvents()
        self.assertFalse(viewer.canvas().viewport().grab().isNull())
        self.assertGreaterEqual(viewer.canvas()._fwd_rows,2)
        self.assertGreaterEqual(viewer.canvas()._rev_rows,1)
        viewer.close()

    def test_dark_theme_and_msa_view(self):
        import ui.theme as theme
        from ui.msa_dialog import MSADialog
        original=theme.is_dark()
        try:
            theme.set_dark(True)
            dialog=MSADialog();dialog.engine.setCurrentText('Built-in DNA star');dialog.input.setPlainText(">a\nACGTACGT\n>b\nACGTTCGT\n>c\nACGTTACGT")
            dialog.run();dialog.show();self.app.processEvents()
            from PySide6.QtTest import QTest
            for _ in range(160):
                if dialog.job.process is None: break
                QTest.qWait(50)
            self.assertIsNotNone(dialog.result)
            self.assertFalse(dialog.grab().isNull())
            dialog.input.append("A")
            self.assertIsNone(dialog.result)
            dialog.close()
        finally:theme.set_dark(original)

if __name__=="__main__":unittest.main()
