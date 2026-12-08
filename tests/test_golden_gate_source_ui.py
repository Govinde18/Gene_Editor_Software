"""Imported Golden Gate records retain annotation snapshots through UI actions."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QTableWidgetItem
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from ui.cloning_panel import GoldenGateTab
from tests.test_golden_gate_annotations import annotated,coding
from tests.test_expanded_cloning import dna

class GoldenGateSourceUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def tool(self):
        g=GoldenGateTab();self.addCleanup(self.cleanup,g);return g
    def cleanup(self,g):g.close();g.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def load(self,g,sources):
        with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=([str(i)+'.gge' for i in range(len(sources))],'')),patch.object(CoreEngine,'parse_file',side_effect=sources):g._load_files()
    def test_import_immediately_displays_complete_source_records_and_does_not_retain_aliases(self):
        g=self.tool();source=annotated('Donor',dna(11,80));source.topology='circular';before=copy.deepcopy(source.to_dict());self.load(g,[source])
        preview=g._workflow.previews[0];self.assertEqual((preview.features.rowCount(),preview.primers.rowCount()),(1,1));self.assertTrue(preview.map.sequence.is_circular)
        preview.views.setCurrentIndex(1);self.app.processEvents();self.assertEqual(preview.viewer.sequence.primers[0].sequence,source.primers[0].sequence)
        source.features[0].name='Changed outside';g._preview_fragment();self.assertEqual(preview.map.sequence.features[0].name,before['features'][0]['name'])
        source.features[0].name=before['features'][0]['name'];self.assertEqual(source.to_dict(),before)
    def test_reverse_complement_preserves_coding_dna_and_ordered_oligo_then_roundtrips(self):
        from core.chemistry import validate_chemistry
        g=self.tool();source=annotated('Donor',dna(11,80));source.chemistry=validate_chemistry(dict(left_type='blunt',right_type='blunt',left_phosphate='yes',right_phosphate='no'));before=copy.deepcopy(source.to_dict());self.load(g,[source])
        g._table.item(0,2).setText('AATG');g._table.item(0,3).setText('GCTT');g._flip();model=g._fragment_source(0)
        self.assertEqual(model.seq,reverse_complement(source.seq));self.assertEqual(coding(model,model.features[0]),coding(source,source.features[0]))
        self.assertEqual(model.primers[0].sequence,source.primers[0].sequence);self.assertEqual((model.primers[0].start,model.primers[0].end,model.primers[0].strand),(48,68,-1))
        self.assertEqual(model.chemistry['left_phosphate'],'no');self.assertEqual(g._table.item(0,2).text(),'AAGC')
        g._flip();self.assertEqual(g._fragment_source(0).to_dict(),before);self.assertEqual(source.to_dict(),before)
    def test_dna_edit_detaches_old_annotations_and_moving_rows_keeps_records_together(self):
        g=self.tool();a,b=annotated('A',dna(11,80)),annotated('B',dna(12,90));self.load(g,[a,b]);g._move(-1)
        self.assertEqual(g._fragment_source(0).features[0].name,b.features[0].name);self.assertEqual(g._table.currentRow(),0)
        g._table.item(0,0).setText('Renamed');self.assertEqual(g._fragment_source(0).name,'Renamed')
        g._table.item(0,1).setText('A'+b.seq[1:]);self.assertEqual(g._fragment_source(0).features,[]);self.assertEqual(g._workflow.previews[0].primers.rowCount(),0)
    def test_unsupported_positional_reverse_is_rejected_before_any_row_changes(self):
        g=self.tool();source=annotated('Exception donor',dna(11,80));source.features[0].qualifiers['transl_except']='(pos:11..13,aa:Sec)';self.load(g,[source]);before=copy.deepcopy(g._fragment_source(0).to_dict())
        g._table.item(0,2).setText('AATG');g._table.item(0,3).setText('GCTT');g._flip()
        self.assertEqual(g._fragment_source(0).to_dict(),before);self.assertEqual(g._table.item(0,2).text(),'AATG');self.assertIn('transl_except',g._result.toPlainText())
    def test_supported_exception_flip_retains_exact_coding_and_primer_and_swaps_fusion_ends(self):
        from smart_tools.translation_exceptions import translated_codons
        g=self.tool();source=annotated('Supported exception',dna(11,80));source.seq=source.seq[:34]+'TCA'+source.seq[37:];source.features[0].qualifiers['transl_except']='(pos:complement(35..37),aa:Sec)';before=copy.deepcopy(source.to_dict());self.load(g,[source])
        g._table.item(0,2).setText('AATG');g._table.item(0,3).setText('GCTT');g._flip();result=g._fragment_source(0)
        self.assertEqual(result.seq,reverse_complement(source.seq));self.assertEqual(result.features[0].qualifiers['transl_except'],'(pos:44..46,aa:Sec)')
        self.assertEqual([aa for aa,pos in translated_codons(result,result.features[0])],[aa for aa,pos in translated_codons(source,source.features[0])]);self.assertEqual(result.primers[0].sequence,source.primers[0].sequence)
        self.assertEqual((g._table.item(0,2).text(),g._table.item(0,3).text()),('AAGC','CATT'));self.assertIn('verified in 1 feature',g._result.toPlainText())
        g._flip();restored=g._fragment_source(0);self.assertEqual(restored.seq,source.seq);self.assertEqual(restored.features[0].qualifiers['transl_except'],source.features[0].qualifiers['transl_except']);self.assertEqual(restored.primers[0].to_dict(),source.primers[0].to_dict());self.assertEqual(source.to_dict(),before)
    def test_supported_exception_flipped_source_can_be_assembled_with_faithful_product_translation(self):
        from smart_tools.translation_exceptions import translated_codons
        g=self.tool();source=annotated('Exception product',dna(11,80));source.features[0].qualifiers['transl_except']='(pos:complement(35..37),aa:Sec)';self.load(g,[source]);g._flip();g._input_mode.setCurrentIndex(1)
        g._table.item(0,2).setText('AATG');g._table.item(0,3).setText('AATG');g._workflow.preview();product=g._workflow._product
        self.assertIsNotNone(product,g._result.toPlainText());f=next(f for f in product.features if f.name==source.features[0].name)
        self.assertEqual([aa for aa,pos in translated_codons(product,f)],[aa for aa,pos in translated_codons(source,source.features[0])]);self.assertFalse(f.qualifiers.get('gge_translation_review'))
    def test_pcr_product_preview_retains_features_and_primers_and_edit_clears_ready_product(self):
        g=self.tool();sources=[annotated('A',dna(11,70)),annotated('B',dna(12,85))];self.load(g,sources);g._input_mode.setCurrentIndex(1)
        for row,(left,right) in enumerate([('AATG','GCTT'),('GCTT','AATG')]):g._table.item(row,2).setText(left);g._table.item(row,3).setText(right)
        g._workflow.preview();product=g._workflow._product;self.assertIsNotNone(product,g._result.toPlainText())
        self.assertEqual(len(product.primers),2);self.assertEqual(len(product.features),4);self.assertIn('Annotations retained: 2 features, 2 primers',product.comments)
        self.assertEqual(g._workflow.previews[-1].features.rowCount(),4);self.assertEqual(g._workflow.previews[-1].primers.rowCount(),2)
        g._table.item(0,1).setText('C'+sources[0].seq[1:]);self.assertIsNone(g._workflow._product);self.assertFalse(g._workflow.assemble_button.isEnabled())
    def test_legacy_chemistry_metadata_survives_flip_without_source_annotations(self):
        g=self.tool();g._add_row();item=g._table.item(0,1);text=dna(11,80);item.setText(text);item.setData(Qt.UserRole,dict(sequence=text,chemistry=dict(left_phosphate='yes',right_phosphate='no')))
        g._flip();model=g._fragment_source(0);self.assertEqual(model.chemistry['left_phosphate'],'no');self.assertEqual(model.chemistry['right_phosphate'],'yes')

    def test_fusion_end_edits_and_column_navigation_preserve_source_sequence_selection(self):
        g=self.tool();self.load(g,[annotated('A',dna(11,80)),annotated('B',dna(12,90))]);g._table.setCurrentCell(0,0)
        preview=g._workflow.previews[0];preview.views.setCurrentIndex(1);self.app.processEvents();preview.viewer.canvas().select_range(12,27)
        source=preview.map.sequence;g._table.setCurrentCell(0,2);g._table.item(0,2).setText('AATG')
        self.assertIs(preview.map.sequence,source);self.assertEqual(preview.viewer.get_selected_range(),(12,27))
        g._table.item(1,1).setText('N'+dna(12,90)[1:]);self.assertIs(preview.map.sequence,source);self.assertEqual(preview.viewer.get_selected_range(),(12,27))

if __name__=='__main__':unittest.main()
