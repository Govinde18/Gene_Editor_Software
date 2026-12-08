"""Literal fragment primers in the compact Gibson workspace (generated DNA)."""
import os,copy,random,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from core.sequence import Sequence
from core.primers import Primer,reverse_complement as rc
from core.features import Feature
from core.engine import CoreEngine
from core.cloning_pcr import prepare_cloning_pcr
from ui.cloning_panel import GibsonTab

def dna(seed,n):return ''.join(random.Random(seed).choices('ACGT',k=n))

class FragmentPrimerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def tool(self):
        core=CoreEngine();core.set_sequence(Sequence(name='Backbone',seq=dna(771,400),topology='linear'))
        w=GibsonTab(core,lambda:None);w.refresh();w._lin_mode.setCurrentIndex(4);w._overlap_tm.setValue(20)
        self.addCleanup(self.dispose,w)
        template=Sequence(name='Donor',seq=dna(772,100),features=[Feature(name='Reporter',type='CDS',start=10,end=80)])
        template.primers=[Primer(name='Saved F',sequence=core.seq_str[-20:]+template.seq[:20]),Primer(name='Saved R',sequence=rc(core.seq_str[:20])+rc(template.seq[-20:]))]
        e=w._insert;e.text.setPlainText(template.seq);e.name.setText(template.name);e._source_sequence=template;e.source_changed.emit()
        return w,template
    def dispose(self,w):
        w.gibson.fragment_controls.timer.stop();w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def select_pair(self,w):
        panel=w.gibson.fragment_controls
        for i in range(2):panel.choices[i].setCurrentIndex(i+1);panel.choose_primer(i,i+1)
        panel.review();return panel
    def test_saved_primers_prepare_literal_product_and_assemble_without_duplicate_tails(self):
        w,template=self.tool();before=copy.deepcopy(template.to_dict());panel=self.select_pair(w)
        self.assertIn('140 bp',panel.status.text())
        w._workflow.preview()
        self.assertIsNotNone(w._workflow._product,w._result.toPlainText())
        self.assertEqual(w._workflow._product.seq,w.core.seq_str+template.seq)
        self.assertEqual(len(w._workflow._product),500)
        self.assertFalse(w.gibson.plan.components[1].pcr)
        prepared=w.gibson.plan.components[1].source
        self.assertEqual(prepared.file_metadata['pcr_review']['product_length'],140)
        self.assertTrue(any(f.label=='Reporter' for f in prepared.features))
        self.assertEqual(template.to_dict(),before)
    def test_edit_invalidates_assembled_product(self):
        w,_=self.tool();panel=self.select_pair(w);w._workflow.preview();self.assertTrue(w._workflow.assemble_button.isEnabled())
        panel.sequences[0].setText('AAA'+panel.sequences[0].text());panel.edited()
        self.assertIsNone(w._workflow._product);self.assertFalse(w._workflow.assemble_button.isEnabled())
    def test_each_fragment_retains_its_own_oligos_and_phosphates(self):
        w,_=self.tool();panel=self.select_pair(w);panel.phosphates[0].setChecked(True);saved=panel.values()
        w._inserts.add();self.assertEqual([p.text() for p in panel.sequences],['',''])
        w._inserts.list.setCurrentRow(0)
        self.assertEqual(panel.values(),saved)
        self.assertTrue(panel.phosphates[0].isChecked())
    def test_one_primer_cannot_silently_fall_back_to_automatic_design(self):
        w,_=self.tool();panel=w.gibson.fragment_controls;panel.sequences[0].setText(dna(772,100)[:20]);panel.edited();panel.review()
        self.assertEqual(panel.status.text(),'Please specify two primers.')
        w._workflow.preview();self.assertIsNone(w._workflow._product);self.assertIn('specify two',w._result.toPlainText())
    def test_reverse_complement_and_direct_mode(self):
        w,_=self.tool();panel=self.select_pair(w);before=panel.sequences[0].text();panel.reverse(0)
        self.assertEqual(panel.sequences[0].text(),rc(before));panel.reverse(0);self.assertEqual(panel.sequences[0].text(),before)
        panel.direct.setChecked(True);self.assertFalse(w._insert.gibson_pcr.isChecked());self.assertFalse(panel.isEnabled())
        panel.pcr.setChecked(True);self.assertTrue(panel.isEnabled())
    def test_source_overlay_contains_matching_sites_without_changing_source(self):
        w,template=self.tool();before=copy.deepcopy(template.to_dict());self.select_pair(w)
        model=w.gibson.source_overlay(template)
        self.assertEqual(len(model.primers),2);self.assertEqual(template.to_dict(),before)
        self.assertEqual(model.primers[-2].end-model.primers[-2].start,20)
    def test_automatic_designed_sequences_are_visible_and_do_not_become_manual_inputs(self):
        w,_=self.tool();w._workflow.preview();self.assertIsNotNone(w._workflow._product,w._result.toPlainText())
        panel=w.gibson.fragment_controls;self.assertTrue(all(s.text() for s in panel.sequences))
        self.assertFalse(any(panel.data().get('gibson_manual_primers',{}).get('sequences',[])))
        first=w._workflow._product.seq;w._workflow.preview();self.assertEqual(w._workflow._product.seq,first)

    def test_action_dialog_cancel_and_close_after_controls_restore_to_embedded_tool(self):
        from PySide6.QtWidgets import QDialog,QCheckBox
        from ui.main_window import MainWindow
        from tests.test_window_view_shortcuts import Store
        with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
        window.core.set_sequence(Sequence(name='Generated dialog vector',seq=dna(788,400),topology='circular'))
        tool=window.current_tab().cloning_panel._gibson
        def inspect(dialog):
            dialog.show();tool._workflow.tabs.setCurrentIndex(1);self.app.processEvents()
            panel=tool.gibson.fragment_controls
            self.assertTrue(panel.cancel.isVisible());self.assertTrue(panel.close_after.isVisible())
            keep=next(c for c in dialog.findChildren(QCheckBox) if c.text()=='Keep cloning window open')
            panel.close_after.setChecked(False);self.assertTrue(keep.isChecked())
            tool._workflow.tabs.setCurrentIndex(0);keep.setChecked(False);self.assertTrue(panel.close_after.isChecked())
            tool._workflow.tabs.setCurrentIndex(1);panel.cancel.click();self.assertEqual(dialog.result(),QDialog.Rejected)
            return QDialog.Rejected
        try:
            with patch.object(QDialog,'exec',inspect):window._show_cloning_tool(0)
            self.assertFalse(tool.gibson.fragment_controls.cancel.isVisible())
            self.assertFalse(tool.gibson.fragment_controls.close_after.isVisible())
        finally:
            window.core._set_dirty(False);window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

class LiteralPCRTests(unittest.TestCase):
    def test_repeated_sites_require_explicit_product_choice(self):
        f=dna(780,20);r=dna(781,20);s=Sequence(seq=f+dna(782,70)+rc(r)+dna(783,40)+f+dna(784,80)+rc(r))
        values=dict(sequences=[f,r],names=['F','R'])
        product,results=prepare_cloning_pcr(s,values);self.assertIsNone(product);self.assertGreater(len(results),1)
        p=results[-1];values['sites']=[p.f_start,p.f_end,p.r_start,p.r_end]
        product,_=prepare_cloning_pcr(s,values);self.assertEqual(product.seq,p.amplicon)
        values['sites']=[999,1000,1001,1002];self.assertIsNone(prepare_cloning_pcr(s,values)[0])
    def test_phosphorylation_follows_input_oligo_when_order_is_reversed(self):
        s=Sequence(seq=dna(785,120));values=dict(sequences=[rc(s.seq[-20:]),s.seq[:20]],names=['R','F'],phosphorylated=[True,False])
        product,_=prepare_cloning_pcr(s,values)
        self.assertEqual(product.seq,s.seq);self.assertEqual(product.chemistry['left_phosphate'],'no');self.assertEqual(product.chemistry['right_phosphate'],'yes')
    def test_origin_crossing_retains_tails_and_annotations(self):
        s=Sequence(seq=dna(786,300),topology='circular',features=[Feature(name='Across',type='misc_feature',start=260,end=280)])
        product,_=prepare_cloning_pcr(s,dict(sequences=['AAAA'+s.seq[240:260],'CCCC'+rc(s.seq[40:60])]))
        self.assertEqual(product.seq,'AAAA'+s.seq[240:]+s.seq[:60]+'GGGG')
        self.assertEqual(product.features[0].start,24)
    def test_ambiguous_or_punctuated_oligos_rejected(self):
        s=Sequence(seq=dna(787,100))
        for bad in (s.seq[:20]+'N',s.seq[:20]+'-',s.seq[:20]+' ' + 'A'):
            with self.assertRaises(ValueError):prepare_cloning_pcr(s,dict(sequences=[bad,rc(s.seq[-20:])]))
