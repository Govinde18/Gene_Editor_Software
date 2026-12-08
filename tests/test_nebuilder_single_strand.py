"""Literal ordered strands, inferred products and UI preparation boundaries."""
import os,copy,tempfile,unittest
from pathlib import Path
from dataclasses import replace
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.experiment_history import validate_history,unpack_snapshot
from cloning.gibson_simulation import GibsonComponent,simulate_gibson,prepared_document,link_gibson_history
from tests.test_gibson_simulation import dna

def fixture(strand=1,left=20,right=25,payload_length=17):
    vector=Sequence(name='Prepared backbone',seq=dna(911,400),topology='linear',features=[Feature(name='Backbone marker',start=40,end=100)])
    payload=dna(912,payload_length);oriented=vector.seq[-left:]+payload+vector.seq[:right]
    ordered=oriented if strand==1 else reverse_complement(oriented)
    source=Sequence(name='Synthetic oligo',seq=oriented,topology='linear',features=[Feature(name='Payload',start=left,end=left+len(payload))])
    return [GibsonComponent(vector,pcr=False,vector=True),GibsonComponent(source,pcr=False,strandedness='single',ordered_sequence=ordered,strand=strand)],payload,ordered

def simulate(parts,**kwargs):return simulate_gibson(parts,method_name='NEBuilder HiFi',overlap=15,**kwargs)

class SingleStrandModelTests(unittest.TestCase):
    def test_both_ordered_strands_reconstruct_exact_product_without_duplicate_arms(self):
        for strand in (1,-1):
            parts,payload,ordered=fixture(strand);before=[copy.deepcopy(c.source.to_dict()) for c in parts]
            plan=simulate(parts)
            self.assertEqual(plan.product.seq,parts[0].source.seq+payload);self.assertEqual(plan.pcr_products[1],ordered)
            self.assertFalse(plan.primers);self.assertFalse(plan.primer_contexts)
            self.assertEqual([len(j[2]) for j in plan.junctions],[20,25]);self.assertEqual([c.source.to_dict() for c in parts],before)
            self.assertEqual(''.join(plan.product.seq[r['start']:r['end']] for r in plan.product.history_colors),payload)
            self.assertEqual(next(f for f in plan.product.features if f.name=='Payload').start,400)

    def test_prepared_document_is_actual_ordered_strand_with_correct_annotations(self):
        for strand in (1,-1):
            parts,payload,ordered=fixture(strand);plan=simulate(parts);prepared=prepared_document(plan,1)
            self.assertEqual(prepared.seq,ordered);self.assertEqual(prepared.file_metadata['strandedness'],'single')
            self.assertEqual(prepared.file_metadata['assembly_orientation'],strand)
            marker=prepared.features[0];self.assertEqual(prepared.seq[marker.start:marker.end],payload if strand==1 else reverse_complement(payload))
            self.assertEqual(prepared.primers,[])

    def test_saved_manifest_and_linked_history_restore_ordered_oligo(self):
        from core.file_io.project import write_project,read_project
        parts,payload,ordered=fixture(-1);parts[1].parent_source=Sequence(name='Original ordered input',seq=ordered,topology='linear')
        plan=simulate(parts);link_gibson_history(plan,plan.product);validate_history(plan.product._saved_provenance)
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'single-stranded.gge';write_project(plan.product,path,[]);loaded,_=read_project(path)
        manifest=loaded.file_metadata['homology_simulation'];self.assertEqual(manifest['components'][1]['ordered_sequence'],ordered)
        self.assertEqual(manifest['components'][1]['strand'],-1)
        nodes=loaded._saved_provenance['nodes'];prepared=[unpack_snapshot(n['snapshot']) for n in nodes if n['kind']=='preparation']
        self.assertTrue(any(s.seq==ordered and s.file_metadata.get('strandedness')=='single' for s in prepared))
        self.assertFalse(any(n['kind']=='pcr' or n['label'].startswith('Selected/oriented template') for n in nodes))
        self.assertEqual(len(nodes[-1]['parents']),2)

    def test_origin_rotation_keeps_payload_color_and_backbone_annotations(self):
        parts,payload,_=fixture();raw=parts[0].source.seq+payload;plan=simulate(parts,origin=390)
        self.assertEqual(plan.product.seq,raw[390:]+raw[:390]);self.assertEqual(''.join(plan.product.seq[r['start']:r['end']] for r in plan.product.history_colors),payload)
        f=next(f for f in plan.product.features if f.name=='Backbone marker');self.assertEqual(plan.product.seq[f.start:f.end],parts[0].source.seq[40:100])

    def test_single_strand_does_not_invent_methylation_or_phosphorylation(self):
        parts,_,_=fixture();parts[0].source.chemistry.update(dam='yes',left_phosphate='yes')
        plan=simulate(parts);self.assertEqual(plan.product.chemistry['dam'],'unknown')
        self.assertEqual(prepared_document(plan,0).chemistry['left_phosphate'],'yes');self.assertEqual(prepared_document(plan,1).chemistry['left_phosphate'],'unknown')

    def test_unsupported_methods_architectures_and_same_operation_vector_pcr_reject(self):
        parts,_,_=fixture()
        for method in ('Gibson Assembly','In-Fusion'):
            with self.subTest(method=method),self.assertRaisesRegex(ValueError,'NEBuilder HiFi'):simulate_gibson(parts,method_name=method)
        for edited in ([replace(parts[0],pcr=True),parts[1]],[parts[0],replace(parts[1],pcr=True)],[parts[0],parts[1],parts[1]],[replace(parts[0],vector=False),parts[1]]):
            with self.subTest(parts=edited),self.assertRaises(ValueError):simulate(edited)
        with self.assertRaises(ValueError):simulate(parts,circular=False)

    def test_bad_oligos_and_order_orientation_disagreements_reject(self):
        parts,_,_=fixture()
        for c in (replace(parts[1],ordered_sequence='A'*len(parts[1].source)),replace(parts[1],strand=0),replace(parts[1],added_prefix='CT'),replace(parts[1],source=Sequence(seq='N'*60)),replace(parts[1],source=Sequence(seq='A'*201),ordered_sequence='A'*201)):
            with self.subTest(component=c),self.assertRaises(ValueError):simulate([parts[0],c])

class SingleStrandUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def tool(self,strand=1):
        from core.engine import CoreEngine
        from ui.cloning_panel import NEBuilderTab
        parts,payload,ordered=fixture(strand);core=CoreEngine();core.set_sequence(parts[0].source)
        tool=NEBuilderTab(core,lambda:None);self.addCleanup(self.dispose,tool);tool.refresh();tool._lin_mode.setCurrentIndex(4)
        tool._insert.text.setPlainText(ordered);tool._insert.name.setText('Ordered donor')
        tool._insert.homology_strandedness.setCurrentIndex(1);tool._insert.orientation.setCurrentIndex(0 if strand==1 else 1)
        return tool,payload,ordered
    def dispose(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def ready(self,w):
        w._workflow.preview();self.assertIsNotNone(w._workflow._product,w._result.toPlainText());return w._workflow._product

    def test_type_choice_uses_direct_oligo_and_copies_original_ordered_strand(self):
        for strand in (1,-1):
            w,payload,ordered=self.tool(strand);self.assertFalse(w._insert.gibson_pcr.isEnabled());self.assertFalse(w._insert.gibson_pcr.isChecked())
            product=self.ready(w);self.assertEqual(product.seq,w.core.sequence.seq+payload);self.assertEqual(w._primers.rowCount(),0)
            self.assertTrue(w.gibson.prepared.item(1,2).text().endswith(' nt'));w.gibson.copy_ordered_oligo();self.assertEqual(self.app.clipboard().text(),ordered)
            self.assertTrue(w._primers.isHidden());self.assertEqual(w._choose_primers_button.text(),'Assembly Options…')
            self.app.clipboard().clear();w.gibson.open_primers.click();self.assertEqual(self.app.clipboard().text(),ordered)

    def test_fragment_switch_preserves_type_and_does_not_apply_it_to_other_fragments(self):
        w,_,_=self.tool();w._inserts.add();self.assertEqual(w._insert.homology_strandedness.currentData(),'double')
        self.assertTrue(w._insert.gibson_pcr.isEnabled());w._inserts.list.setCurrentRow(0)
        self.assertEqual(w._insert.homology_strandedness.currentData(),'single');self.assertFalse(w._insert.gibson_pcr.isChecked())

    def test_edit_invalidates_ordered_copy_and_same_operation_vector_pcr_is_explained(self):
        w,_,ordered=self.tool();self.ready(w);self.app.clipboard().setText('sentinel');w._insert.text.setPlainText(ordered+'A')
        self.assertIsNone(w.gibson.plan);self.assertFalse(w.gibson.copy_oligo_button.isEnabled());w.gibson.copy_ordered_oligo();self.assertEqual(self.app.clipboard().text(),'sentinel')
        w._insert.text.setPlainText(ordered);w._preparation.setCurrentIndex(1);w._workflow.preview();self.assertIsNone(w._workflow._product);self.assertIn('Prepare vector PCR separately',w._result.toPlainText())

    def test_inspector_shows_ordered_strand_with_complement_hidden(self):
        from unittest.mock import patch
        from PySide6.QtWidgets import QDialog
        from ui.cloning_preview import CloningPreview
        w,_,ordered=self.tool(-1);self.ready(w);seen=[]
        def inspect(dialog):
            view=dialog.findChild(CloningPreview);seen.append(view.map.sequence.seq)
            self.assertEqual(view.map.sequence.file_metadata['strandedness'],'single');self.assertFalse(view.viewer._act_comp.isChecked())
            return QDialog.Rejected
        with patch.object(QDialog,'exec',inspect):w.gibson.inspect_prepared(1)
        self.assertEqual(seen,[ordered])

    def test_loading_saved_ordered_oligo_selects_single_strand_type(self):
        from core.file_io.project import write_project
        w,_,ordered=self.tool();prepared=prepared_document(simulate(fixture(-1)[0]),1)
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'ordered.gge';write_project(prepared,path,[]);w._insert.homology_strandedness.setCurrentIndex(0);w._insert._load_path(str(path))
        self.assertEqual(w._insert.homology_strandedness.currentData(),'single');self.assertFalse(w._insert.gibson_pcr.isChecked())
        self.assertEqual(w._insert.text.toPlainText(),reverse_complement(ordered))

    def test_direct_assembly_options_hide_pcr_settings_and_cancel_preserves_ready_product(self):
        from ui.homology_options_dialog import HomologyOptionsDialog
        w,_,_=self.tool();product=self.ready(w);before=w._overlap.value();dialog=HomologyOptionsDialog(w);self.addCleanup(self.dispose,dialog)
        self.assertEqual(dialog.windowTitle(),'Assembly Options');self.assertEqual(dialog.choose.text(),'Apply Options')
        self.assertTrue(dialog.controls['_tm'].isHidden());self.assertTrue(dialog.controls['_allocation'].isHidden())
        dialog.controls['_overlap'].setValue(30);dialog.reject();self.assertEqual(w._overlap.value(),before);self.assertIs(w._workflow._product,product)

if __name__=='__main__':unittest.main()
