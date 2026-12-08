import os,random,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.primers import Primer,reverse_complement as rc
from core.features import Feature
from core.pcr_plan import plan_pcr,PCRResult


def fixture():
    rng=random.Random(12012);dna=''.join(rng.choice('ACGT') for _ in range(240))
    return Sequence(name='Synthetic PCR',seq=dna,topology='linear')


class PCRPlans(unittest.TestCase):
    def test_tailed_product_sequence_and_annealed_tm(self):
        s=fixture();f=Primer(name='F',sequence='AAAAAA'+s.seq[20:40]);r=Primer(name='R',sequence='CCCCCC'+rc(s.seq[160:180]))
        products,counts=plan_pcr(s,f,r);self.assertEqual(counts,(1,1));self.assertEqual(len(products),1)
        p=products[0];self.assertEqual(p.amplicon,'AAAAAA'+s.seq[20:180]+'GGGGGG')
        from primer_design.tm_calculator import tm_nearest_neighbor
        self.assertEqual(p.fwd.tm,tm_nearest_neighbor(s.seq[20:40]))
    def test_repeated_sites_are_enumerated_not_chosen(self):
        s=fixture();s.seq=s.seq[:80]+s.seq[20:40]+s.seq[100:]
        products,counts=plan_pcr(s,Primer(sequence=s.seq[20:40]),Primer(sequence=rc(s.seq[160:180])))
        self.assertEqual(counts,(2,1));self.assertEqual({p.f_start for p in products},{20,80})
    def test_circular_origin_crossing_binding_site(self):
        s=fixture();s.topology='circular';f=Primer(sequence=s.seq[230:]+s.seq[:10]);r=Primer(sequence=rc(s.seq[50:70]))
        products,_=plan_pcr(s,f,r);self.assertEqual(len(products),1)
        p=products[0];self.assertTrue(p.wraps);self.assertEqual(p.amplicon,s.seq[230:]+s.seq[:70])
        # Reverse site itself straddles the origin.
        products,_=plan_pcr(s,Primer(sequence=s.seq[180:200]),Primer(sequence=rc(s.seq[230:]+s.seq[:10])))
        self.assertEqual(products[0].amplicon,s.seq[180:]+s.seq[:10])
    def test_outward_overlapping_and_multirevolution_are_rejected(self):
        s=fixture();f=Primer(sequence=s.seq[100:120]);r=Primer(sequence=rc(s.seq[20:40]))
        self.assertEqual(plan_pcr(s,f,r)[0],[])
        r=Primer(sequence=rc(s.seq[110:130]));self.assertEqual(plan_pcr(s,f,r)[0],[])
        s.topology='circular';f.strand=1;r.strand=-1
        with self.assertRaises(ValueError):PCRResult(s,f,r,100,120,95,115)
    def test_compound_hidden_and_origin_features_remap(self):
        s=fixture();s.topology='circular';s.features=[Feature(name='joined',start=0,end=240,parts=[[232,240],[0,6]]),Feature(name='hidden',start=20,end=30,visible=False),Feature(name='exception',start=40,end=50,qualifiers={'transl_except':'(pos:41..43,aa:Sec)'})]
        p=plan_pcr(s,Primer(sequence='AAA'+s.seq[230:]+s.seq[:10]),Primer(sequence=rc(s.seq[70:90])))[0][0]
        features=p.features_in_amplicon();self.assertEqual([f.name for f in features],['joined','hidden'])
        self.assertEqual(features[0].parts,[[5,13],[13,19]]);self.assertFalse(features[1].visible);self.assertIn('positional',p.feature_warnings[0])
        self.assertEqual(s.features[0].parts,[[232,240],[0,6]])
    def test_invalid_ambiguous_and_excessive_inputs_fail_explicitly(self):
        s=fixture()
        for oligo in ('ACGTNACGTACG','ACGT-ACGTACG','A'*301):
            with self.assertRaises(ValueError):plan_pcr(s,Primer(sequence=oligo),Primer(sequence='ACGTACGTACGT'))
        with self.assertRaises(ValueError):plan_pcr(Sequence(seq='A'*200001),Primer(sequence='A'*20),Primer(sequence='T'*20))


class PCRReviewUI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def window(self,repeated=False):
        from core.engine import CoreEngine
        from ui.pcr_window import PCRWindow
        core=CoreEngine();s=fixture()
        if repeated:s.seq=s.seq[:80]+s.seq[20:40]+s.seq[100:]
        core.set_sequence(s);w=PCRWindow(core);self.addCleanup(w.reject)
        w._fwd_seq.setText(s.seq[20:40]);w._rev_seq.setText(rc(s.seq[160:180]));w._run();
        from PySide6.QtTest import QTest
        import time
        started=time.monotonic()
        while w._job.process is not None and time.monotonic()-started<20:QTest.qWait(30)
        self.assertIsNone(w._job.process,w._status.text());return core,w
    def test_multiple_products_require_selection_and_input_edits_clear_preview(self):
        core,w=self.window(True);self.assertIsNone(w.result);self.assertEqual(len(w._plans),2)
        w._products.setCurrentIndex(1);self.assertIsNotNone(w.result);self.assertIsNotNone(w._amplicon_sequence())
        w._fwd_seq.setText('A'+w._fwd_seq.text());self.assertIsNone(w.result);self.assertEqual(w._seq_view.toPlainText(),'')
    def test_changed_template_blocks_copy_and_product_creation(self):
        core,w=self.window();self.assertIsNotNone(w.result);self.app.clipboard().setText('preserve')
        core.sequence.seq='A'+core.sequence.seq[1:];w._copy_product();self.assertEqual(self.app.clipboard().text(),'preserve');self.assertIsNone(w._amplicon_sequence())
    def test_product_provenance_and_ambiguous_input(self):
        core,w=self.window();product=w._amplicon_sequence();self.assertIn('pcr_review',product.file_metadata)
        self.assertEqual(product.file_metadata['pcr_review']['forward']['start'],20)
        w._fwd_seq.setText('N'+w._fwd_seq.text());w._run();self.assertIsNone(w.result);self.assertIn('ambiguous',w._status.text())
    def test_alignment_reflow_keeps_column_selection_and_context(self):
        from ui.alignment_workspace import AlignmentWorkspace
        from core.alignment_io import validate_context
        w=AlignmentWorkspace(dict(format='gge-alignment',version=1,names=['one','two'],rows=['ACGT'*250,'ACGT'*250],molecule='DNA'));self.addCleanup(lambda:setattr(w,'_close_approved',True));self.addCleanup(w.reject)
        w.width_choice.setCurrentText('40');w.start.setValue(43);w.end.setValue(49);w.select_range();self.assertEqual(w.text.textCursor().selectedText(),'GTACGTA')
        w.width_choice.setCurrentText('120');self.assertEqual(w.text.textCursor().selectedText(),'GTACGTA');self.assertEqual(w._block_width,120)
        self.assertEqual(validate_context(w.snapshot())['block_columns'],'120')
        w.width_choice.setCurrentText('Fit width');self.assertGreaterEqual(w._block_width,10);self.assertEqual(w.start.value(),43)


if __name__=='__main__':unittest.main()
