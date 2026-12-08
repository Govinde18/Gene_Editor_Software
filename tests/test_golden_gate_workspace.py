"""Golden Gate dialogs, source selection, product/history and exact primer Copy."""
import os,copy,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QSettings,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.experiment_history import unpack_snapshot,validate_history
from ui.cloning_panel import GoldenGateTab
from ui.golden_gate_options import GoldenGateEnzymesDialog,GoldenGatePrimerOptions,read_settings
from ui.golden_gate_junctions import GoldenGateJunctionDialog
from tests.test_golden_gate_scarless import dna


class GoldenGateWorkspaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,widget):
        widget.close();widget.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def tool(self):
        core=CoreEngine();core.set_sequence(Sequence(name='Vector',seq=dna(301,350),topology='circular',features=[Feature(name='Vector marker',start=10,end=55)]))
        tool=GoldenGateTab(core=core);self.addCleanup(self.cleanup,tool);return tool
    def fill(self,tool,count=2):
        for i in range(count):
            if i>=tool._table.rowCount():tool._add_row()
            tool._table.item(i,0).setText('Donor '+str(i+1));tool._table.item(i,1).setText(dna(300+i))
    def ready(self,tool):
        tool._workflow.preview();self.assertIsNotNone(tool._workflow._product,tool._result.toPlainText());return tool._workflow._product

    def test_vector_insertion_preserves_origin_and_source_and_copies_real_annotations(self):
        tool=self.tool();before=copy.deepcopy(tool.core.sequence.to_dict());tool.activate_mode(1);self.fill(tool)
        tool.golden.input.start.setValue(90);product=self.ready(tool)
        self.assertEqual(product.seq,tool.core.sequence.seq[:89]+dna(300)+dna(301)+tool.core.sequence.seq[89:])
        self.assertEqual([tool._workflow.tabs.tabText(i) for i in range(3)],['Vector','Fragments (2)','Product'])
        self.assertEqual(tool._workflow.previews[0].map.sequence.features[0].name,'Vector marker')
        self.assertEqual(product.features[0].name,'Vector marker');self.assertEqual(product.features[0].start,10)
        self.assertEqual(tool.core.sequence.to_dict(),before);self.assertEqual(tool._primers.rowCount(),6)

    def test_vector_replacement_from_feature_selection_removes_only_selected_bases(self):
        tool=self.tool();tool.activate_mode(0);self.fill(tool,1)
        tool.golden.select_feature(Feature(name='Replaced region',start=90,end=120))
        product=self.ready(tool)
        self.assertEqual(product.seq,tool.core.sequence.seq[:90]+dna(300)+tool.core.sequence.seq[120:])
        self.assertEqual(tool.golden.opening.currentIndex(),1)
        tool.golden.input.start.setValue(91);tool.golden.input.end.setValue(122)
        self.assertIsNone(tool._workflow._product);self.assertFalse(tool._workflow.assemble_button.isEnabled())

    def test_selected_donor_region_retains_parent_and_restores_annotation_coordinates(self):
        tool=self.tool();self.fill(tool);tool._input_mode.setCurrentIndex(2);tool._table.setCurrentCell(0,0)
        tool._select_gg_region(10,90);selected=tool._selected_gg_source(0)
        self.assertEqual(selected.seq,dna(300)[10:90]);self.assertEqual(tool._fragment_source(0).seq,dna(300))
        product=self.ready(tool);self.assertEqual(product.seq,dna(300)[10:90]+dna(301))
        plan=tool._scarless_plan;self.assertEqual(plan.parent_sources[0].seq,dna(300))
        tool._table.setCurrentCell(0,0);tool._flip()
        from core.primers import reverse_complement
        self.assertEqual(tool._selected_gg_source(0).seq,reverse_complement(selected.seq))

    def test_product_assembly_records_restorable_input_pcr_and_digest_molecules(self):
        tool=self.tool();self.fill(tool);tool._input_mode.setCurrentIndex(2);product=self.ready(tool)
        received=[];tool.product_ready.connect(lambda p,r:received.append(p));tool._workflow.assemble()
        self.assertEqual(len(received),1);history=received[0]._saved_provenance;validate_history(history)
        self.assertEqual(len(history['nodes']),7)
        for index in range(2):
            input_node,pcr,digest=history['nodes'][3*index:3*index+3]
            self.assertEqual(unpack_snapshot(input_node['snapshot']).seq,dna(300+index))
            self.assertEqual(unpack_snapshot(pcr['snapshot']).seq,tool._scarless_plan.prepared[index][1])
            self.assertEqual(pcr['parents'],[input_node['id']]);self.assertEqual(digest['parents'],[pcr['id']])
        self.assertEqual(unpack_snapshot(history['nodes'][-1]['snapshot']).seq,product.seq)

    def test_rename_and_copy_use_complete_ordered_primers_without_invalidating_dna(self):
        tool=self.tool();self.fill(tool);tool._input_mode.setCurrentIndex(2);product=self.ready(tool)
        tool._primers.item(0,0).setText('Custom forward');self.assertIs(tool._workflow._product,product)
        self.assertEqual(tool._scarless_plan.primers[0].name,'Custom forward')
        self.assertEqual(tool._scarless_plan.product_primers[0].name,'Custom forward')
        self.assertFalse(tool._primers.item(0,1).flags()&Qt.ItemIsEditable)
        tool._copy_gg_primer_data();text=self.app.clipboard().text()
        self.assertIn('Custom forward\t'+tool._scarless_plan.primers[0].sequence,text)
        self.assertEqual(len(text.splitlines()),5)
        self.app.clipboard().setText('Keep existing clipboard');tool._table.item(0,1).setText(dna(302))
        tool._copy_gg_primer_data();self.assertEqual(self.app.clipboard().text(),'Keep existing clipboard')

    def test_adjusting_overhang_windows_changes_primers_but_preserves_product(self):
        tool=self.tool();self.fill(tool);tool._input_mode.setCurrentIndex(2);product=self.ready(tool)
        original=product.seq;sources,key=tool._gg_sources_key()
        dialog=GoldenGateJunctionDialog(sources,key[0],key[1],tool._gg_offsets);self.addCleanup(self.cleanup,dialog)
        self.assertEqual(dialog.table.rowCount(),2)
        # A valid independent fixed-window choice from the sequence oracle.
        from cloning.golden_gate_scarless import choose_junctions
        selected=choose_junctions([s.seq for s in sources],4,True,[1,None]);tool._gg_offsets=[k for k,s in selected]
        product=self.ready(tool);self.assertEqual(product.seq,original);self.assertEqual(tool._scarless_plan.junctions[0][0],1)

    def test_primer_options_cancel_and_validation_are_transactional(self):
        tool=self.tool();before=copy.deepcopy(tool._gg_primer_options)
        dialog=GoldenGatePrimerOptions(tool);self.addCleanup(self.cleanup,dialog)
        dialog.clamp.setText('NN');dialog.accept();self.assertEqual(dialog.result(),QDialog.Rejected);self.assertIn('unambiguous',dialog.error.text())
        dialog.clamp.setText('GC');dialog.tm.setValue(65);dialog.reject()
        self.assertEqual(tool._gg_primer_options,before)
        dialog.accept();self.assertEqual(dialog.result(),QDialog.Accepted);self.assertEqual(dialog.value['clamp'],'GC')

    def test_settings_cancel_does_not_write_and_accept_preserves_filtered_checks(self):
        with tempfile.TemporaryDirectory() as directory:
            store=QSettings(str(Path(directory)/'settings.ini'),QSettings.IniFormat)
            dialog=GoldenGateEnzymesDialog(store=store);self.addCleanup(self.cleanup,dialog)
            self.assertEqual(dialog.default.currentText(),'BsaI');self.assertEqual(len(dialog.selected()),9)
            dialog.find.setText('PaqCI')
            for i in range(dialog.enzymes.count()):
                item=dialog.enzymes.item(i);item.setCheckState(Qt.Checked if item.data(Qt.UserRole)=='PaqCI' else Qt.Unchecked)
            dialog.reject();self.assertFalse(store.contains('cloning/golden_gate_enzymes'))
            dialog.accept();self.assertEqual(read_settings(store),dict(enzymes=['PaqCI'],default='PaqCI'))

    def test_settings_reject_empty_selection_and_recover_malformed_storage(self):
        with tempfile.TemporaryDirectory() as directory:
            store=QSettings(str(Path(directory)/'settings.ini'),QSettings.IniFormat);store.setValue('cloning/golden_gate_enzymes','malformed')
            self.assertEqual(read_settings(store)['default'],'BsaI')
            dialog=GoldenGateEnzymesDialog(store=store);self.addCleanup(self.cleanup,dialog)
            for i in range(dialog.enzymes.count()):dialog.enzymes.item(i).setCheckState(Qt.Unchecked)
            dialog.accept();self.assertEqual(dialog.result(),QDialog.Rejected);self.assertIn('at least one',dialog.note.text())

    def test_existing_prepared_and_manual_modes_remain_available_without_vector_requirement(self):
        tool=self.tool();self.assertEqual(tool._workflow.tabs.count(),2)
        tool.activate_mode(1);tool._input_mode.setCurrentIndex(0)
        self.assertFalse(tool.golden.active());self.assertFalse(tool._workflow.tabs.isTabVisible(0))
        self.assertEqual(tool._input_mode.currentIndex(),0)

    def test_planned_source_overlays_show_exact_bonds_and_raised_tails(self):
        from core.primer_duplex import primer_duplex
        tool=self.tool();tool.activate_mode(1);self.fill(tool);tool.golden.input.start.setValue(90);self.ready(tool)
        for preview in tool._workflow.previews[:2]:
            source=preview.map.sequence
            self.assertEqual(len(source.primers),2)
            for primer in source.primers:
                bases=primer_duplex(source,primer)
                self.assertTrue(any(b.state=='unpaired' for b in bases))
                self.assertTrue(any(b.state=='match' for b in bases))
                self.assertFalse(any(b.state in ('mismatch','ambiguous') for b in bases))
        self.assertEqual(tool.core.sequence.primers,[])
        tool._primers.item(0,0).setText('Vector custom F')
        self.assertEqual(tool._workflow.previews[0].map.sequence.primers[0].name,'Vector custom F')

    def test_origin_wrapped_donor_overlay_retains_original_source_and_exact_binding(self):
        from core.primer_duplex import primer_duplex
        tool=self.tool();self.fill(tool);source=Sequence(name='Circular donor',seq=dna(300),topology='circular')
        item=tool._table.item(0,1);item.setData(Qt.UserRole,dict(sequence=source.seq,source=source.to_dict()))
        tool._input_mode.setCurrentIndex(2);tool._table.setCurrentCell(0,0);tool._select_gg_region(90,80)
        self.ready(tool);tool._preview_fragment();overlay=tool._workflow.fragment_map.sequence
        self.assertEqual(overlay.seq,source.seq);self.assertTrue(overlay.is_circular)
        self.assertEqual(len(overlay.primers),2);self.assertGreater(overlay.primers[0].end,len(source))
        for p in overlay.primers:self.assertFalse(any(b.state=='mismatch' for b in primer_duplex(overlay,p)))
        self.assertEqual(source.primers,[])

    def test_reverse_vector_display_coordinates_match_exact_replacement_product(self):
        from core.primers import reverse_complement
        tool=self.tool();tool.activate_mode(0);self.fill(tool,1)
        tool.golden.input.orientation.setCurrentIndex(1);tool.golden.select_region(90,120)
        source=reverse_complement(tool.core.sequence.seq);self.assertEqual(tool.golden.canvas.sequence.seq,source)
        product=self.ready(tool);self.assertEqual(product.seq,source[:90]+dna(300)+source[120:])

    def test_invalid_orientation_preserves_source_and_blocks_product_with_reason(self):
        tool=self.tool();tool.core.sequence.features[0].type='CDS';tool.core.sequence.features[0].strand=-1;tool.core.sequence.features[0].qualifiers['transl_except']='(pos:11..13,aa:Sec)'
        before=copy.deepcopy(tool.core.sequence.to_dict());tool.activate_mode(0);self.fill(tool,1)
        tool.golden.input.orientation.setCurrentIndex(1);tool._workflow.preview()
        self.assertIsNone(tool._workflow._product);self.assertIn('review',tool._result.toPlainText())
        self.assertEqual(tool.core.sequence.to_dict(),before)

    def test_feature_detection_updates_preview_snapshot_without_editing_input_document(self):
        from ui.feature_library_dialog import FeatureLibraryDialog
        tool=self.tool();tool.activate_mode(0);self.fill(tool,1);before=copy.deepcopy(tool.core.sequence.to_dict())
        def detect(dialog):
            dialog.core.add_feature(Feature(name='Detected test feature',start=130,end=160));return QDialog.Accepted
        with patch.object(FeatureLibraryDialog,'exec',detect):tool._detect_gg_features(vector=True)
        self.assertIn('Detected test feature',[f.name for f in tool.golden.canvas.sequence.features])
        self.assertEqual(tool.core.sequence.to_dict(),before)

if __name__=='__main__':unittest.main()
