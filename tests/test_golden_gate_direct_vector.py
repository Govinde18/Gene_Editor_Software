"""Existing circular-vector digestion, mixed preparation and actual UI selection."""
import copy,os,random,re,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.chemistry import default_chemistry
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from cloning.golden_gate_vector_digest import digest_vector
from cloning.golden_gate_scarless import plan_scarless,prepared_document,link_history


def fixture(enzyme='BsaI'):
    e=GOLDEN_GATE_ENZYMES[enzyme];width=e['overhang'];left='AATG'[:width];right='GCTT'[:width];site=e['pattern'];gap=e['cut_offset']
    for seed in range(1,101):
        dna=lambda k:''.join(random.Random(seed*100+k).choices('ACGT',k=100))
        a,b,c,gene=dna(1),dna(2),dna(3),dna(10)
        text=a+right+'T'*gap+reverse_complement(site)+c+site+'A'*gap+left+b
        product=a+right+gene+left+b
        if sum(len(re.findall('(?='+s+')',text+text[:len(s)-1])) for s in (site,reverse_complement(site)))!=2:continue
        if any(s in gene or s in product+product[:len(s)-1] for s in (site,reverse_complement(site))):continue
        chemistry=default_chemistry();chemistry.update(dam='yes',dcm='no',cpg='no')
        source=Sequence(name='Generated Golden Gate vector',seq=text,topology='circular',features=[Feature(name='Retained marker',type='CDS',start=10,end=70)],primers=[Primer(name='Saved vector oligo',sequence=text[20:40],start=20,end=40)],chemistry=chemistry)
        insert=Sequence(name='Generated insert',seq=gene,topology='linear',features=[Feature(name='Insert marker',type='CDS',start=20,end=80)])
        return source,insert,left+b+a+right,product
    raise AssertionError('No site-free synthetic fixture for '+enzyme)


class DirectVectorModelTests(unittest.TestCase):
    def test_every_geometry_retains_verified_backbone_and_surviving_origin(self):
        for enzyme in GOLDEN_GATE_ENZYMES:
            with self.subTest(enzyme=enzyme):
                source,insert,expected_backbone,expected_product=fixture(enzyme);before=copy.deepcopy(source.to_dict())
                digest=digest_vector(source,enzyme);self.assertEqual(digest.backbone.seq,expected_backbone)
                plan=plan_scarless([digest.backbone,insert],enzyme,direct_vector=digest,origin=digest.original_origin)
                self.assertEqual(plan.product.seq,expected_product);self.assertEqual(len(plan.primers),2);self.assertEqual(plan.primer_pairs[0],[])
                self.assertEqual(plan.product.features[0].start,10)
                self.assertEqual(len(plan.product.history_colors),1)
                region=plan.product.history_colors[0];self.assertEqual(plan.product.seq[region['start']:region['end']],insert.seq)
                self.assertEqual(source.to_dict(),before)

    def test_direct_vector_history_never_invents_vector_pcr(self):
        from core.experiment_history import unpack_snapshot
        source,insert,backbone,expected=fixture();digest=digest_vector(source)
        plan=plan_scarless([digest.backbone,insert],direct_vector=digest,origin=digest.original_origin);link_history(plan,plan.product)
        nodes=plan.product._saved_provenance['nodes'];self.assertEqual([n['kind'] for n in nodes],['source','preparation','source','pcr','preparation','cloning'])
        self.assertEqual(unpack_snapshot(nodes[0]['snapshot']).seq,source.seq)
        self.assertEqual(unpack_snapshot(nodes[1]['snapshot']).seq,backbone)
        self.assertEqual(unpack_snapshot(nodes[-1]['snapshot']).seq,expected)

    def test_prepared_documents_record_known_phosphates_and_pcr_methylation(self):
        source,insert,_,_=fixture();digest=digest_vector(source)
        plan=plan_scarless([digest.backbone,insert],direct_vector=digest)
        self.assertTrue(prepared_document(plan,0).is_circular)
        direct=prepared_document(plan,0,digested=True);pcr=prepared_document(plan,1);cut=prepared_document(plan,1,digested=True)
        self.assertEqual((direct.chemistry['dam'],direct.chemistry['left_phosphate']),('yes','yes'))
        self.assertEqual((pcr.chemistry['dam'],pcr.chemistry['left_phosphate']),('no','no'))
        self.assertEqual((cut.chemistry['dam'],cut.chemistry['left_phosphate']),('no','yes'))
        self.assertEqual(plan.product.chemistry['dam'],'unknown')

    def test_incompatible_fixed_windows_and_multiple_site_vectors_are_rejected(self):
        source,insert,_,_=fixture();digest=digest_vector(source)
        with self.assertRaisesRegex(ValueError,'fixed'):plan_scarless([digest.backbone,insert],direct_vector=digest,offsets=[1,0])
        source.seq+='GGTCTC'+'A'*20
        with self.assertRaisesRegex(ValueError,'exactly one'):digest_vector(source)


class DirectVectorUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def cleanup(self,widget):
        from PySide6.QtCore import QCoreApplication,QEvent
        widget.close();widget.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def tool(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import GoldenGateTab
        from PySide6.QtCore import Qt
        source,insert,backbone,expected=fixture();core=CoreEngine();core.set_sequence(source)
        tool=GoldenGateTab(core=core);self.addCleanup(self.cleanup,tool)
        if tool._enzyme_combo.findText('BsaI')<0:tool._enzyme_combo.addItem('BsaI')
        tool._enzyme_combo.setCurrentText('BsaI');tool.activate_mode(0)
        tool._table.item(0,0).setText(insert.name);item=tool._table.item(0,1);item.setText(insert.seq);item.setData(Qt.UserRole,dict(sequence=insert.seq,source=insert.to_dict()))
        return tool,expected

    def ready(self,tool):
        tool._workflow.preview();self.assertIsNotNone(tool._workflow._product,tool._result.toPlainText());return tool._workflow._product

    def test_automatic_direct_vector_has_only_insert_primers_and_fixed_overhangs(self):
        tool,expected=self.tool();before=copy.deepcopy(tool.core.sequence.to_dict())
        self.assertEqual(tool.golden.preparation.currentIndex(),1);self.assertFalse(tool.golden.input.start.isEnabled())
        product=self.ready(tool);self.assertEqual(product.seq,expected);self.assertEqual(len(tool._planned_primers),2)
        self.assertEqual(len(tool._workflow.previews[0].map.sequence.primers),1)
        self.assertEqual(tool._scarless_plan.junctions[0][0],4);self.assertEqual(tool._scarless_plan.junctions[-1][0],0)
        self.assertEqual(tool.core.sequence.to_dict(),before)

    def test_inspecting_direct_vector_feature_preserves_ready_product(self):
        tool,_=self.tool();product=self.ready(tool)
        tool.golden.select_feature(tool.golden.source().features[0]);self.assertIs(tool._workflow._product,product)

    def test_direct_prepared_inspector_shows_real_input_vector_and_digest(self):
        from PySide6.QtWidgets import QDialog,QTabWidget
        from ui.cloning_preview import CloningPreview
        tool,_=self.tool();self.ready(tool);seen=[]
        def inspect(dialog):
            tabs=dialog.findChild(QTabWidget);seen.extend([tabs.widget(i).map.sequence.clone() for i in range(tabs.count())]);return QDialog.Rejected
        with patch.object(QDialog,'exec',inspect):tool._inspect_gg_prepared(0)
        self.assertEqual(len(seen),2);self.assertTrue(seen[0].is_circular);self.assertFalse(seen[1].is_circular)
        self.assertEqual(seen[0].seq,tool.core.sequence.seq);self.assertEqual(seen[1].seq,tool._scarless_plan.direct_vector.backbone.seq)

    def test_circular_sequence_selection_defines_donor_region_through_actual_view_signals(self):
        from PySide6.QtCore import Qt
        from ui.cloning_panel import GoldenGateTab
        from core.engine import CoreEngine
        from tests.test_golden_gate_scarless import dna
        core=CoreEngine();tool=GoldenGateTab(core=core);self.addCleanup(self.cleanup,tool);tool._add_row()
        source=Sequence(name='Circular donor',seq=dna(300),topology='circular')
        item=tool._table.item(0,1);item.setText(source.seq);item.setData(Qt.UserRole,dict(sequence=source.seq,source=source.to_dict()))
        tool._input_mode.setCurrentIndex(2)
        preview=next(p for p in tool._workflow.previews if p.map is tool._workflow.fragment_map)
        tool.resize(1050,760);tool.show();tool._workflow.tabs.setCurrentIndex(1);preview.views.setCurrentIndex(1);self.app.processEvents()
        preview.viewer.canvas()._select_parts([(90,100),(0,80)]);self.app.processEvents()
        self.assertEqual(tool._selected_gg_source(0).seq,source.seq[90:]+source.seq[:80])

    def test_main_sequence_selection_copies_vector_and_sets_replacement(self):
        from ui.main_window import MainWindow,NAV_SEQ
        from tests.test_golden_gate_scarless import dna
        window=MainWindow();window.core.new_sequence('Main selected vector',dna(301,350),'circular');window.core._set_dirty(False)
        self.addCleanup(self.cleanup,window);window.show();tab=window.current_tab();tab.set_nav(NAV_SEQ);self.app.processEvents()
        tab.seq_viewer.canvas().select_range(90,120);tool=tab.cloning_panel._gg;tool.activate_mode(0);tool.golden.use_main_selection()
        self.assertEqual((tool.golden.opening.currentIndex(),tool.golden.input.start.value(),tool.golden.input.end.value()),(1,91,120))
        self.assertEqual(tool.golden.source().seq,window.core.sequence.seq)

if __name__=='__main__':unittest.main()
