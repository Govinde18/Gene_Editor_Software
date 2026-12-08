"""Inline vector preparation, generated DNA only."""
import os,copy,random,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent,Qt
from core.sequence import Sequence
from core.features import Feature
from core.engine import CoreEngine
from core.primers import Primer,reverse_complement as rc
from ui.cloning_panel import GibsonTab

def dna(seed,n):return ''.join(random.Random(seed).choices('ACGT',k=n))

class InlineVectorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def tool(self,sequence=None):
        source=sequence or Sequence(name='Generated vector',seq=dna(7201,600),topology='circular',features=[Feature(name='Marker',type='CDS',start=200,end=350)])
        if not source.primers:source.primers=[Primer(name='Vector.FOR',sequence=source.seq[100:120]),Primer(name='Vector.REV',sequence=rc(source.seq[480:500]))]
        core=CoreEngine();core.set_sequence(source);w=GibsonTab(core,lambda:None);w.refresh();w._overlap_tm.setValue(20)
        self.addCleanup(self.dispose,w);return w
    def dispose(self,w):
        w.gibson.vector_controls.timer.stop();w.gibson.fragment_controls.timer.stop();w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def pair(self,w):
        p=w.gibson.vector_controls;p.choose_mode(0)
        for i in range(2):p.choices[i].setCurrentIndex(i+1);p.choose_primer(i,i+1)
        p.review();return p
    def test_saved_primers_amplify_region_and_preserve_source(self):
        w=self.tool();before=copy.deepcopy(w.core.sequence.to_dict());p=self.pair(w)
        self.assertIn('400 bp',p.status.text());product=p.prepared();self.assertEqual(product.seq,w.core.seq_str[100:500])
        self.assertTrue(any(f.label=='Marker' for f in product.features));self.assertEqual(product.file_metadata['pcr_review']['product_length'],400)
        self.assertEqual(w.core.sequence.to_dict(),before)
    def test_vector_and_fragment_literal_primers_assemble_without_a_second_pcr(self):
        w=self.tool();p=self.pair(w);backbone=p.prepared().seq;insert=dna(7202,80)
        w._insert.text.setPlainText(insert);fragment=w.gibson.fragment_controls
        for field,text in zip(fragment.sequences,(backbone[-20:]+insert[:20],rc(backbone[:20])+rc(insert[-20:]))):field.setText(text)
        fragment.edited();fragment.review();w._workflow.preview()
        self.assertIsNotNone(w._workflow._product,w._result.toPlainText());self.assertEqual(w._workflow._product.seq,backbone+insert)
        self.assertTrue(all(not c.pcr for c in w.gibson.plan.components));self.assertEqual(len(w._workflow._product),480)
    def test_custom_tails_and_phosphorylation_are_retained_once(self):
        w=self.tool();p=self.pair(w)
        p.sequences[0].setText(dna(7203,17)+p.sequences[0].text());p.sequences[1].setText(dna(7204,19)+p.sequences[1].text());p.edited();p.phosphates[0].setChecked(True)
        product=p.prepared();self.assertEqual(product.seq,dna(7203,17)+w.core.seq_str[100:500]+rc(dna(7204,19)))
        self.assertEqual(product.chemistry['left_phosphate'],'yes')
        insert=dna(7205,80);w._insert.text.setPlainText(product.seq[-20:]+insert+product.seq[:20]);w._insert.gibson_pcr.setChecked(False);w._workflow.preview()
        self.assertEqual(w._workflow._product.seq,product.seq+insert)
        p.sequences[0].setText(p.sequences[0].text()+'A');p.edited();self.assertIsNone(w._workflow._product)
    def test_partial_pair_blocks_assembly(self):
        w=self.tool();p=w.gibson.vector_controls;p.choose_mode(0);p.sequences[0].setText(w.core.seq_str[100:120]);p.edited();p.review()
        self.assertEqual(p.status.text(),'Please specify two primers.')
        w._insert.text.setPlainText(dna(7206,80));w._workflow.preview();self.assertIsNone(w._workflow._product)
    def test_orientation_reverses_product_and_swaps_phosphates(self):
        w=self.tool();p=self.pair(w);p.phosphates[0].setChecked(True);before=p.prepared()
        w.gibson.vector_orientation.setCurrentIndex(1);after=p.prepared()
        self.assertEqual(after.seq,rc(before.seq));self.assertEqual(after.chemistry['right_phosphate'],'yes')
    def test_reverse_button_and_inactive_modes_keep_the_pair(self):
        w=self.tool();p=self.pair(w);text=p.sequences[0].text();p.reverse(0);self.assertEqual(p.sequences[0].text(),rc(text));p.reverse(0)
        p.choose_mode(1);self.assertFalse(p.isEnabled());self.assertFalse(p.active());p.choose_mode(0);self.assertEqual(p.sequences[0].text(),text)
    def test_repeated_binding_products_require_explicit_choice(self):
        f=dna(7210,20);r=dna(7211,20);s=Sequence(name='Repeated vector',seq=f+dna(7212,80)+rc(r)+dna(7213,90)+f+dna(7214,80)+rc(r))
        w=self.tool(s);p=w.gibson.vector_controls;p.choose_mode(0)
        for field,text in zip(p.sequences,(f,r)):field.setText(text)
        p.edited();p.review();self.assertGreater(p.products.count(),2)
        with self.assertRaisesRegex(ValueError,'Choose one'):p.prepared()
        p.select_product(1);self.assertGreater(len(p.prepared()),0)
    def test_direct_linear_vector_and_source_switch_restore_correct_oligos(self):
        w=self.tool();p=self.pair(w);saved=p.values()
        w.gibson.vector=Sequence(name='Other linear',seq=dna(7220,300),topology='linear');w._workflow.refresh_sources();p.choose_mode(2)
        self.assertFalse(p.active());self.assertEqual(w.gibson._vector()[0].seq,w.gibson.vector.seq)
        self.assertFalse(any(s.text() for s in p.sequences));w.gibson.vector=None;w._workflow.refresh_sources();p.choose_mode(0)
        self.assertEqual(p.values(),saved)
    def test_restriction_sites_are_explicit_and_map_click_keeps_restriction_mode(self):
        s=Sequence(name='Restriction vector',seq='AAAAGAATTCAAAA'+dna(7221,70)+'GAATTCAAAA',topology='circular')
        w=self.tool(s);p=w.gibson.vector_controls;w._enz1.setCurrentText('EcoRI');w._enz2.setCurrentText('(none)');p.choose_mode(1)
        self.assertEqual(p.sites.count(),2)
        with self.assertRaisesRegex(ValueError,'exact enzyme cut'):w.gibson._vector()
        p.sites.setCurrentRow(1);p.sites.item(1).setSelected(True);p.select_sites();cut=w.gibson.cut_choices[0].currentData()
        self.assertIsNotNone(cut);w._workflow._select_opening(cut);self.assertEqual(w._lin_mode.currentIndex(),2)
        self.assertEqual(len(w.gibson._vector()[0]),len(s))
    def test_shared_footer_follows_both_source_tabs(self):
        w=self.tool();p=w.gibson.vector_controls;footer=w.gibson.fragment_controls.product_footer
        w._workflow.tabs.setCurrentIndex(0);self.assertIs(footer.parentWidget(),p.sidebar)
        w._workflow.tabs.setCurrentIndex(1);self.assertIs(footer.parentWidget(),w.gibson.fragment_controls.sidebar)
        w._workflow.tabs.setCurrentIndex(2);self.assertIsNot(w._workflow.name.parentWidget(),footer)
    def test_generated_vector_pair_is_displayed_without_becoming_manual(self):
        w=self.tool();p=w.gibson.vector_controls;p.choose_mode(0);w._insert.text.setPlainText(dna(7222,100));w._workflow.preview()
        self.assertIsNotNone(w._workflow._product,w._result.toPlainText());self.assertTrue(all(s.text() for s in p.sequences));self.assertFalse(any(p.manual.get('sequences',[])))
        before=w._workflow._product.seq;w._workflow.preview();self.assertEqual(w._workflow._product.seq,before)
    def test_origin_crossing_vector_pcr_selects_the_actual_source_arc(self):
        w=self.tool();p=w.gibson.vector_controls;p.choose_mode(0)
        for field,text in zip(p.sequences,(w.core.seq_str[500:520],rc(w.core.seq_str[80:100]))):field.setText(text)
        p.edited();p.review();self.assertEqual(p.prepared().seq,w.core.seq_str[500:]+w.core.seq_str[:100])
        self.assertIn('across origin',p.region_label.text())
        self.assertEqual(w._workflow.vector_map._selection_parts,[(500,600),(0,100)])
    def test_linear_template_pcr_can_amplify_an_internal_vector_region(self):
        w=self.tool(Sequence(name='Linear template',seq=dna(7223,600),topology='linear'));p=self.pair(w)
        self.assertEqual(p.prepared().seq,w.core.seq_str[100:500]);self.assertEqual(w.gibson._vector()[0].seq,p.prepared().seq)
    def test_repeated_source_tab_switching_keeps_new_preview_models_valid(self):
        from PySide6.QtCore import QAbstractItemModel
        from ui.cloning_preview import CloningPreview
        for iteration in range(8):
            core=CoreEngine();core.set_sequence(Sequence(name='Repeated window',seq=dna(7230+iteration,400)))
            w=GibsonTab(core,lambda:None)
            try:
                for stage in (1,0,2,0,1,2)*5:w._workflow.tabs.setCurrentIndex(stage)
                probe=CloningPreview()
                try:self.assertIsInstance(probe.primers.model(),QAbstractItemModel)
                finally:probe.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
            finally:self.dispose(w)
