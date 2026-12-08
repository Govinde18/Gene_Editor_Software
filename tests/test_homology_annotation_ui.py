"""Homology source trimming/reversal is reflected in usable product annotations."""
import os,copy,unittest,tempfile
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.cloning_panel import CloningPanel
from tests.test_homology_annotations import vector,donor,coding,binding,dna

class HomologyAnnotationUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def panel(self):
        c=CoreEngine();c.set_sequence(vector());panel=CloningPanel(c);self.addCleanup(self.cleanup,panel);return c,panel
    def cleanup(self,panel):panel.close();panel.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def load(self,g,source):
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'donor.gge');writer=CoreEngine();writer.set_sequence(source.clone());writer.save(path);g._insert._load_path(path)
        g._insert.start.setValue(21);g._insert.end.setValue(150);g._insert.orientation.setCurrentIndex(1)
    def setup_plan(self,g,source):
        g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);self.load(g,source);g._workflow.preview()
        self.assertTrue(g._workflow.assemble_button.isEnabled(),g._result.toPlainText());return g._workflow._product

    def test_all_three_families_keep_oriented_donor_and_vector_records_in_product(self):
        c,panel=self.panel();source=donor();before=copy.deepcopy(c.sequence.to_dict());donor_before=copy.deepcopy(source.to_dict())
        for g in (panel._gibson,panel._in_fusion,panel._nebuilder):
            with self.subTest(method=type(g).__name__):
                product=self.setup_plan(g,source)
                # Gibson adds its two designed oligos to the six copied source
                # records; input provenance uses history colours, not a new feature.
                self.assertEqual((len(product.features),len(product.primers)),(6,8) if hasattr(g,'gibson') else (7,6))
                if hasattr(g,'gibson'):
                    self.assertEqual([p.sequence for p in product.primers[-2:]],[p.sequence for p in g._designed])
                for f in source.features[:2]:
                    mapped=next(q for q in product.features if q.name==f.name);self.assertEqual(coding(product,mapped),coding(source,f));self.assertEqual(mapped.strand,-f.strand)
                for primer in source.primers[:3]:
                    mapped=next(q for q in product.primers if q.name==primer.name);self.assertEqual(mapped.sequence,primer.sequence);self.assertEqual(binding(product,mapped),binding(source,primer))
                duplicates=[q for q in product.primers if q.name=='Duplicate donor oligo'];self.assertEqual(len(duplicates),2);self.assertIsNot(duplicates[0],duplicates[1])
                self.assertEqual(g._plan.annotation_counts['donor'],dict(features=2,primers=3,omitted=2,translation_review=0))
                self.assertEqual(g._workflow.previews[-1].primers.rowCount(),8 if hasattr(g,'gibson') else 6);self.assertIn('Retained donor annotations: 2 features, 3 primers.',product.comments)
        self.assertEqual(c.sequence.to_dict(),before);self.assertEqual(source.to_dict(),donor_before)

    def test_trimmed_records_are_omitted_with_explanation_and_rename_keeps_counts(self):
        c,panel=self.panel();g=panel._gibson;product=self.setup_plan(g,donor())
        self.assertNotIn('Trimmed feature',[f.name for f in product.features]);self.assertNotIn('Trimmed oligo',[p.name for p in product.primers]);self.assertIn('Trimmed feature',g._result.toPlainText())
        g._primers.item(0,0).setText('User chosen PCR primer');self.assertIs(g._workflow._product,product)
        self.assertIn('Retained donor annotations: 2 features, 3 primers.',g._result.toPlainText());self.assertIn('Retained vector annotations:',product.comments)
        self.assertIn('User chosen PCR primer',product.comments)

    def test_legacy_gibson_and_infusion_plans_keep_annotations_and_report_counts(self):
        c,panel=self.panel()
        for g in (panel._gibson,panel._in_fusion):
            g._design_mode.setCurrentIndex(1);product=self.setup_plan(g,donor())
            self.assertEqual(len(product.primers),8 if hasattr(g,'gibson') else 6);self.assertIn('Retained donor annotations: 2 features, 3 primers.',product.comments)

    def test_edit_or_remove_copied_vector_primer_invalidates_ready_annotations(self):
        for operation in ('edit','remove'):
            c,panel=self.panel();g=panel._gibson;product=self.setup_plan(g,donor());old=c.sequence.primers[0]
            if operation=='edit':
                updated=copy.deepcopy(old);updated.name='Changed source primer';c.update_primer(old,updated)
            else:c.remove_primer(old)
            self.assertIsNone(g._workflow._product);self.assertFalse(g._workflow.assemble_button.isEnabled());self.assertIn('edited or removed',g._workflow.status.text())
            self.assertEqual(product.primers[0].name,'Prefix oligo')

    def test_added_primer_keeps_snapshot_with_notice_and_undo_keeps_ready_plan(self):
        from core.primers import Primer
        c,panel=self.panel();g=panel._gibson;product=self.setup_plan(g,donor());count=len(product.primers)
        c.add_primer(Primer(name='New source oligo',sequence=c.seq_str[200:220],start=200,end=220))
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview());self.assertEqual(len(product.primers),count)
        self.assertIn('preview again to include',g._workflow.status.text());c.undo();self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())
        self.assertIn('match the preview again',g._workflow.status.text())

    def test_visibility_and_tm_cache_changes_preserve_ready_annotations(self):
        c,panel=self.panel();g=panel._gibson;product=self.setup_plan(g,donor())
        c.set_primer_visibility([c.sequence.primers[0]],False);c.sequence.primers[0].tm=73;c.primers_modified()
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())

    def test_primer_color_and_undo_keep_gibson_plan_ready_and_refresh_source_map(self):
        c,panel=self.panel();g=panel._gibson;product=self.setup_plan(g,donor());dna=product.seq
        c.set_primer_color([c.sequence.primers[0]],'#9c27b0')
        self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview())
        self.assertEqual(g._workflow.vector_map.sequence.primers[0].color,'#9c27b0');self.assertEqual(product.seq,dna)
        c.undo();self.assertIs(g._workflow._product,product);self.assertTrue(g._workflow._current_preview());self.assertEqual(product.seq,dna)

    def test_invalid_reverse_exception_is_blocked_for_review_but_does_not_prevent_dna_plan(self):
        from smart_tools.translation_exceptions import translated_codons
        c,panel=self.panel();source=donor();source.features[0].qualifiers['transl_except']='(pos:34..36,aa:Sec)'
        product=self.setup_plan(panel._gibson,source);feature=next(f for f in product.features if f.name=='Donor forward')
        self.assertTrue(feature.qualifiers.get('gge_translation_review'));self.assertEqual(panel._gibson._plan.annotation_counts['donor']['translation_review'],1)
        with self.assertRaisesRegex(ValueError,'review'):translated_codons(product,feature)
        self.assertIn('translation-coordinate review',product.comments)

    def test_valid_reverse_exception_is_verified_through_donor_preparation_and_product(self):
        from smart_tools.translation_exceptions import translated_codons
        c,panel=self.panel();source=donor();source.features[0].qualifiers['transl_except']='(pos:35..37,aa:Sec)'
        for g in (panel._gibson,panel._in_fusion,panel._nebuilder):
            product=self.setup_plan(g,source);feature=next(f for f in product.features if f.name=='Donor forward')
            self.assertFalse(feature.qualifiers.get('gge_translation_review'));self.assertEqual(g._plan.annotation_counts['donor']['translation_review'],0)
            self.assertEqual([aa for aa,pos in translated_codons(source,source.features[0])],[aa for aa,pos in translated_codons(product,feature)])
            self.assertIn('Verified cloning coordinate transfer',product.comments);self.assertGreaterEqual(len(feature.qualifiers['gge_coding_remap']),2)

    def test_moving_distinct_insert_records_preserves_annotations_and_result_order(self):
        c,panel=self.panel();g=panel._gibson;first=donor();self.load(g,first);g._inserts.add();second=donor();second.name='Second donor';second.seq=dna(3806,160)
        for feature in second.features:feature.name='Second '+feature.name
        for primer in second.primers:primer.name='Second '+primer.name
        from core.primers import reverse_complement
        for primer in second.primers:
            size=primer.end-primer.start;tail=primer.sequence[:-size];segment=second.seq[primer.start:primer.end]
            primer.sequence=tail+(reverse_complement(segment) if primer.strand<0 else segment)
        self.load(g,second);g._inserts.move(-1);g._workflow.preview();product=g._workflow._product;self.assertIsNotNone(product,g._result.toPlainText())
        self.assertTrue(product.seq.startswith(second.seq[20:150].translate(str.maketrans('ACGT','TGCA'))[::-1]))
        for f in second.features[:2]:self.assertEqual(coding(product,next(q for q in product.features if q.name==f.name)),coding(second,f))

if __name__=='__main__':unittest.main()
