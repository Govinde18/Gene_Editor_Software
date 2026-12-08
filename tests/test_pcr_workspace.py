"""Everyday PCR template/primer/product workflow on generated reference DNA."""
import os,unittest,random,copy,time
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from unittest.mock import patch
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog,QDialogButtonBox,QSpinBox
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement as rc
from core.engine import CoreEngine
from core.pcr_primer_choice import choose_pcr_primers
from core.pcr_plan import plan_pcr
from ui.pcr_window import PCRWindow


def fixture():
    rng=random.Random(75011);dna=''.join(rng.choices('ACGT',k=900))
    return Sequence(name='Generated PCR template',seq=dna,topology='circular',features=[Feature(name='Retained',type='CDS',start=150,end=390)],primers=[Primer(name='Forward',sequence=dna[100:122],start=100,end=122),Primer(name='Reverse',sequence=rc(dna[478:500]),start=478,end=500,strand=-1)])


class PCRPrimerChoiceTests(unittest.TestCase):
    def test_terminal_primers_reproduce_requested_region(self):
        source=fixture();before=copy.deepcopy(source.to_dict());choice=choose_pcr_primers(source,101,500)
        products,counts=plan_pcr(source,Primer(sequence=choice.forward),Primer(sequence=choice.reverse))
        self.assertEqual(products[0].amplicon,source.seq[100:500]);self.assertEqual(counts,(1,1));self.assertEqual(source.to_dict(),before)
        self.assertTrue(18<=len(choice.forward)<=35);self.assertTrue(18<=len(choice.reverse)<=35)
    def test_origin_crossing_region_is_not_reversed_or_duplicated(self):
        source=fixture();choice=choose_pcr_primers(source,801,120)
        self.assertEqual(choice.region,source.seq[800:]+source.seq[:120]);self.assertTrue(choice.region.startswith(choice.forward));self.assertTrue(choice.region.endswith(rc(choice.reverse)))
    def test_invalid_or_too_short_design_requests_are_explicit(self):
        for start,end,tm in ((1,30,60),(0,500,60),(1,500,float('nan')),(1,500,80)):
            with self.assertRaises(ValueError):choose_pcr_primers(fixture(),start,end,tm)
        source=fixture();source.seq='N'+source.seq[1:]
        with self.assertRaisesRegex(ValueError,'resolved'):choose_pcr_primers(source,1,500)


class PCRWorkspaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.core=CoreEngine();self.core.set_sequence(fixture());self.before=copy.deepcopy(self.core.sequence.to_dict());self.window=PCRWindow(self.core,region=[(100,500)]);self.window.show();self.app.processEvents();self.workspace=self.window._workspace
    def tearDown(self):self.window.reject();self.window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def wait(self):
        start=time.monotonic()
        while self.window._job.process is not None and time.monotonic()-start<20:QTest.qWait(30)
        self.assertIsNone(self.window._job.process,self.window._status.text())
    def calculate(self):
        self.workspace.primer_combos[0].setCurrentIndex(1);self.workspace.primer_combos[1].setCurrentIndex(2);self.workspace.calculate.click();self.wait();self.assertIsNotNone(self.window.result,self.window._status.text())
    def test_template_and_inline_saved_primers_keep_source_unchanged(self):
        self.assertEqual([self.workspace.tabs.tabText(i) for i in range(3)],['Template','Product','Analysis']);self.calculate()
        self.assertEqual(self.workspace.primer_edits[0].text(),self.core.sequence.primers[0].sequence)
        self.assertEqual(self.workspace.product.map.sequence.seq,self.core.seq_str[100:500]);self.assertEqual(self.core.sequence.to_dict(),self.before)
        self.assertTrue(self.workspace.create.isEnabled());self.assertFalse(self.window.grab().isNull())
    def test_product_views_contain_retained_features_and_selectable_primer_sites(self):
        self.calculate();product=self.workspace.product;self.assertTrue(any(f.label=='Retained' for f in product.map.sequence.features))
        product.views.setCurrentIndex(1);self.app.processEvents();self.assertIsNone(product.viewer.canvas().core)
        primer=product.viewer.sequence.primers[0];product.viewer.canvas()._select_primer(primer)
        self.assertEqual(product.viewer.get_selected_text(),primer.sequence);self.assertEqual(self.core.sequence.to_dict(),self.before)
    def test_end_choices_and_product_name_are_retained_without_adding_duplex_bases(self):
        self.calculate();self.workspace.product_name.setText('My PCR product');self.workspace.phosphates[0].setChecked(True);self.workspace.polymerase.setCurrentIndex(1)
        product=self.window._amplicon_sequence();self.assertEqual(product.name,'My PCR product');self.assertEqual(product.chemistry['left_phosphate'],'yes');self.assertEqual(product.chemistry['right_phosphate'],'no')
        self.assertEqual(product.chemistry['left_type'],'3prime');self.assertEqual(product.chemistry['left_overhang'],'A');self.assertEqual(product.seq,self.core.seq_str[100:500]);self.assertEqual(product.file_metadata['pcr_preparation']['duplex_length'],400)
    def test_input_change_clears_product_view_and_blocks_creation(self):
        self.calculate();self.workspace.primer_edits[0].setText('A'+self.workspace.primer_edits[0].text())
        self.assertIsNone(self.window.result);self.assertIsNone(self.workspace.product.map.sequence);self.assertFalse(self.workspace.create.isEnabled())
    def test_overlong_input_is_not_silently_truncated_or_given_a_tm(self):
        self.workspace.primer_edits[0].setText('A'*301);self.assertEqual(self.window._fwd_seq.text(),'A'*301)
        self.assertIn('at most 300',self.workspace.primer_info[0].text());self.window._run();self.assertIsNone(self.window.result);self.assertFalse(self.workspace.create.isEnabled())
    def test_reversed_input_order_tracks_phosphorylation_and_tm_by_bound_primer(self):
        self.workspace.primer_combos[0].setCurrentIndex(2);self.workspace.primer_combos[1].setCurrentIndex(1);self.workspace.phosphates[0].setChecked(True);self.workspace.calculate.click();self.wait()
        self.assertIsNotNone(self.window.result);product=self.window._amplicon_sequence()
        self.assertEqual(product.seq,self.core.seq_str[100:500]);self.assertEqual(product.chemistry['left_phosphate'],'no');self.assertEqual(product.chemistry['right_phosphate'],'yes')
        self.assertFalse(product.file_metadata['pcr_preparation']['forward_phosphorylated']);self.assertTrue(product.file_metadata['pcr_preparation']['reverse_phosphorylated'])
        self.assertIn(f'{self.window.result.rev.tm:.1f}',self.workspace.primer_info[0].text())
    def test_identical_oligos_with_different_modifications_have_unknown_end_phosphorylation(self):
        primer='ACGTCAGATCGTACCTGACG';self.core.set_sequence(Sequence(seq='G'*20+primer+'CATG'*25+rc(primer)+'C'*20,topology='linear'))
        self.window._fwd_seq.setText(primer);self.window._rev_seq.setText(primer);self.workspace.phosphates[0].setChecked(True);self.workspace.calculate.click();self.wait()
        if self.window.result is None:self.window._products.setCurrentIndex(1)
        self.assertIsNotNone(self.window.result);product=self.window._amplicon_sequence()
        self.assertEqual(product.chemistry['left_phosphate'],'unknown');self.assertEqual(product.chemistry['right_phosphate'],'unknown');self.assertIn('ambiguous',self.workspace.state.text())
    def test_automatic_choice_uses_initial_selected_region_and_cancel_is_safe(self):
        with patch.object(QDialog,'exec',return_value=QDialog.Rejected):self.workspace.choose_primers()
        self.assertEqual(self.window._fwd_seq.text(),'')
        def choose(dialog):
            spins=dialog.findChildren(QSpinBox);self.assertEqual([s.value() for s in spins],[101,500]);dialog.findChild(QDialogButtonBox).accepted.emit();return dialog.result()
        with patch.object(QDialog,'exec',choose):self.workspace.choose_primers()
        self.wait();self.assertIsNotNone(self.window.result,self.window._status.text());self.assertEqual(self.window.result.amplicon,self.core.seq_str[100:500])
    def test_changing_source_invalidates_product_and_refreshes_template_map(self):
        self.calculate();self.core.do(__import__('core.commands',fromlist=['InsertCommand']).InsertCommand(20,'ACGT'))
        self.assertIsNone(self.window.result);self.assertIsNone(self.workspace.product.map.sequence);self.assertEqual(self.workspace.source.map.sequence.seq,self.core.seq_str)
    def test_create_opens_the_named_reviewed_product_and_native_save_preserves_ends(self):
        import tempfile
        from pathlib import Path
        self.calculate();self.workspace.product_name.setText('Reviewed result');self.workspace.polymerase.setCurrentIndex(2);self.workspace.phosphates[1].setChecked(True);self.workspace.close_after.setChecked(False)
        opened=[];self.window.open_in_new_tab.connect(opened.append);self.workspace.create.click();self.assertEqual(len(opened),1)
        self.assertTrue(self.window.isVisible())
        self.assertEqual(opened[0].name,'Reviewed result');self.assertEqual(opened[0].seq,self.core.seq_str[100:500])
        product_core=CoreEngine();product_core.set_sequence(opened[0])
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'product.gge';product_core.save(str(path));loaded=CoreEngine();loaded.load_file(str(path))
            self.assertEqual(loaded.sequence.chemistry['right_phosphate'],'yes');self.assertEqual(loaded.sequence.chemistry['right_overhang'],'G')
            self.assertEqual(loaded.sequence.file_metadata['pcr_preparation']['duplex_length'],400)
        self.assertEqual(self.core.sequence.to_dict(),self.before)
    def test_preview_name_changes_do_not_copy_construct_history_until_creation(self):
        self.calculate()
        from core.experiment_history import link_product
        with patch('core.experiment_history.link_product',wraps=link_product) as linked:
            for name in ('New','New product','Final product'):self.workspace.product_name.setText(name)
            self.workspace.phosphates[0].setChecked(True);linked.assert_not_called()
            self.workspace.close_after.setChecked(True);self.workspace.create.click();self.assertEqual(linked.call_count,1);self.assertFalse(self.window.isVisible())
    def test_analysis_create_action_also_honors_keep_window_open(self):
        self.calculate();self.workspace.close_after.setChecked(False);opened=[];self.window.open_in_new_tab.connect(opened.append)
        self.window._open_tab();self.assertEqual(len(opened),1);self.assertTrue(self.window.isVisible())


if __name__=='__main__':unittest.main()
