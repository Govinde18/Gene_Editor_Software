"""Method-specific preparation, declared junction additions and source evidence."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.features import Feature
from core.engine import CoreEngine
from core.chemistry import default_chemistry
from core.primer_duplex import primer_duplex
from ui.cloning_panel import GibsonTab,InFusionTab,NEBuilderTab
from ui.homology_options_dialog import HomologyOptionsDialog
from tests.test_golden_gate_scarless import dna


class HomologyMethodWorkspaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,widget):widget.close();widget.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def tool(self,kind):
        core=CoreEngine();core.set_sequence(Sequence(name='Generated vector',seq=dna(101,400),topology='circular',features=[Feature(name='Vector marker',type='CDS',start=20,end=80)]))
        tool=kind(core,lambda:None);self.addCleanup(self.cleanup,tool);tool.refresh();tool._lin_pos.setValue(121)
        tool._insert.name.setText('Generated gene');tool._insert.text.setPlainText(dna(102,120));tool._insert._source_sequence=Sequence(name='Generated gene',seq=dna(102,120),topology='linear',features=[Feature(name='Donor marker',type='CDS',start=10,end=100)])
        tool._insert.source_changed.emit();return tool
    def ready(self,tool):
        tool._workflow.preview();self.assertIsNotNone(tool._workflow._product,tool._result.toPlainText());return tool._workflow._product

    def test_three_methods_keep_own_report_metadata_and_history_identity(self):
        for kind,method in ((GibsonTab,'Gibson Assembly'),(InFusionTab,'In-Fusion'),(NEBuilderTab,'NEBuilder HiFi')):
            with self.subTest(method=method):
                tool=self.tool(kind);product=self.ready(tool);self.assertTrue(tool._result.toPlainText().startswith(method+' simulation'))
                manifest=product.file_metadata['gibson_simulation' if kind is GibsonTab else 'homology_simulation'];self.assertEqual(manifest['method'],method)
                result=[];tool.product_ready.connect(lambda p,r:result.append(p));tool._workflow.assemble()
                self.assertEqual(result[-1]._saved_provenance['nodes'][-1]['label'],method)

    def test_infusion_exposes_length_choices_without_unused_overlap_tm_controls(self):
        tool=self.tool(InFusionTab);self.assertEqual(tool.gibson.mode.count(),2);self.assertEqual(tool._overlap.value(),15)
        self.assertFalse(tool.gibson.supports_overlap_tm);self.ready(tool)
        self.assertTrue(all(len(s)==15 for a,b,s in tool._plan.junctions))
        dialog=HomologyOptionsDialog(tool);self.addCleanup(self.cleanup,dialog);self.assertTrue(dialog.junctions.isColumnHidden(2))

    def test_nebuilder_has_separate_overlap_tm_and_vector_free_modes(self):
        tool=self.tool(NEBuilderTab);self.assertEqual(tool.gibson.mode.count(),3);self.assertTrue(tool.gibson.supports_overlap_tm)
        dialog=HomologyOptionsDialog(tool);self.addCleanup(self.cleanup,dialog);self.assertFalse(dialog.junctions.isColumnHidden(2))
        tool.gibson.set_mode(2);tool._inserts.list.setCurrentRow(0);tool._insert.text.setPlainText(dna(102,120))
        tool._inserts.add();tool._inserts.list.setCurrentRow(1);tool._insert.text.setPlainText(dna(103,120));tool.gibson.circular.setChecked(False)
        product=self.ready(tool);self.assertEqual(product.seq,dna(102,120)+dna(103,120));self.assertFalse(product.is_circular)

    def test_added_bases_change_junctions_and_primer_tails_but_never_template(self):
        for kind in (GibsonTab,InFusionTab,NEBuilderTab):
            with self.subTest(method=kind.__name__):
                tool=self.tool(kind);before=copy.deepcopy(tool.core.sequence.to_dict());raw=tool._insert._source_sequence.seq
                tool._insert.homology_prefix.setText(' ct ');tool._insert.homology_suffix.setText('gg')
                product=self.ready(tool);self.assertEqual(product.seq,tool.core.sequence.seq[:120]+'CT'+raw+'GG'+tool.core.sequence.seq[120:])
                self.assertEqual(tool._plan.components[1].added_prefix,'CT');self.assertEqual(tool._plan.primer_contexts[0][1],raw)
                feature=next(f for f in product.features if f.name=='Donor marker');self.assertEqual(product.seq[feature.start:feature.end],raw[10:100])
                self.assertEqual(''.join(product.seq[r['start']:r['end']] for r in product.history_colors),'CT'+raw+'GG')
                self.assertEqual(tool.core.sequence.to_dict(),before);self.assertEqual(tool._insert._source_sequence.seq,raw)

    def test_additions_survive_fragment_switching_and_direct_preparation_rejects_them(self):
        tool=self.tool(InFusionTab);tool._insert.homology_prefix.setText('CT');tool._insert.homology_suffix.setText('GG')
        tool.gibson.set_mode(1);tool._inserts.list.setCurrentRow(1);tool._insert.text.setPlainText(dna(103,120));tool._insert.homology_prefix.setText('TTA')
        tool._inserts.list.setCurrentRow(0);self.assertEqual((tool._insert.homology_prefix.text(),tool._insert.homology_suffix.text()),('CT','GG'))
        tool._insert.gibson_pcr.setChecked(False);tool._workflow.preview();self.assertIsNone(tool._workflow._product);self.assertIn('requires PCR',tool._result.toPlainText())

    def test_source_primer_overlays_keep_literal_binding_with_declared_additions(self):
        tool=self.tool(NEBuilderTab);tool._insert.homology_prefix.setText('CT');tool._insert.homology_suffix.setText('GG');self.ready(tool)
        source=tool._workflow.fragment_map.sequence
        self.assertEqual(len(source.primers),2)
        for primer in source.primers:
            bases=primer_duplex(source,primer);self.assertTrue(any(b.state=='unpaired' for b in bases));self.assertFalse(any(b.state=='mismatch' for b in bases))

    def test_pcr_preparations_record_unmethylated_unphosphorylated_inputs(self):
        from cloning.gibson_simulation import prepared_document
        tool=self.tool(NEBuilderTab);tool._preparation.setCurrentIndex(1);self.ready(tool)
        for i in range(2):
            prepared=prepared_document(tool._plan,i)
            self.assertEqual((prepared.chemistry['dam'],prepared.chemistry['left_phosphate']),('no','no'))
        self.assertEqual(tool._plan.product.chemistry['dam'],'no')

    def test_construct_shortcuts_skip_hidden_vector_in_free_assembly(self):
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest
        tool=self.tool(NEBuilderTab);tool.gibson.set_mode(2);tool.show();self.app.processEvents()
        QTest.keyClick(tool._workflow,Qt.Key_1,Qt.ControlModifier|Qt.ShiftModifier);self.assertEqual(tool._workflow.tabs.currentIndex(),1)
        QTest.keyClick(tool._workflow,Qt.Key_2,Qt.ControlModifier|Qt.ShiftModifier);self.assertEqual(tool._workflow.tabs.currentIndex(),2)
        QTest.keyClick(tool._workflow,Qt.Key_BracketRight,Qt.ControlModifier|Qt.ShiftModifier);self.assertEqual(tool._workflow.tabs.currentIndex(),1)

if __name__=='__main__':unittest.main()
