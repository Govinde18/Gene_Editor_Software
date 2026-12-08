"""Actual PCR/direct intermediates, fixed ends, saved history and staged UI."""
import os,copy,tempfile,unittest
from pathlib import Path
from dataclasses import replace
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.experiment_history import unpack_snapshot,validate_history
from cloning.golden_gate_mixed import MixedComponent,plan_mixed,prepared_document,link_history
from cloning.golden_gate_vector_digest import digest_vector
from tests.test_golden_gate_direct_vector import fixture as vector_fixture
from tests.test_gibson_simulation import dna

def flanked(payload,left='GCTT',right='CGAG',name='Direct donor'):
    prefix='GCGCGGTCTCA';suffix='TGAGACCGCGC'
    source=Sequence(name=name,seq=prefix+left+payload+right+suffix,topology='linear',features=[Feature(name='Direct donor body',start=len(prefix)+4,end=len(prefix)+4+len(payload))])
    source.primers=[Primer(name='Retained donor oligo',sequence=payload[10:30],start=len(prefix)+14,end=len(prefix)+34)]
    return source

def fixture():
    vector,donor,backbone,_=vector_fixture();direct=flanked(donor.seq);payload=dna(900,90)
    pcr=Sequence(name='PCR donor',seq=payload,topology='linear',features=[Feature(name='PCR region',start=10,end=50)])
    parts=[MixedComponent(vector,'digest',True),MixedComponent(direct,'digest'),MixedComponent(pcr,'pcr')]
    return parts,backbone+donor.seq+'CGAG'+payload

class MixedGoldenGateModelTests(unittest.TestCase):
    def test_literal_three_component_product_and_only_pcr_template_primers(self):
        parts,expected=fixture();before=[copy.deepcopy(c.source.to_dict()) for c in parts];plan=plan_mixed(parts)
        self.assertEqual(plan.product.seq,expected);self.assertEqual([len(p) for p in plan.primer_pairs],[0,0,2])
        self.assertEqual(plan.overhangs,['GCTT','CGAG','AATG']);self.assertEqual(plan.fixed,[True,True,True]);self.assertEqual(len(plan.contexts),2)
        f,r=plan.primers;template=parts[2].source.seq
        self.assertTrue(template.startswith(f.annealing_region));self.assertTrue(template.endswith(reverse_complement(r.annealing_region)))
        self.assertEqual(plan.prepared[2][1],f.overlap_region+template+reverse_complement(r.overlap_region));self.assertEqual([c.source.to_dict() for c in parts],before)

    def test_actual_inputs_and_digests_keep_annotations_without_invented_direct_pcr(self):
        parts,_=fixture();plan=plan_mixed(parts)
        for i in (0,1):
            self.assertEqual(prepared_document(plan,i).seq,parts[i].source.seq)
            digest=prepared_document(plan,i,digested=True);self.assertEqual(digest.seq,plan.digested[i].insert);self.assertEqual(digest.chemistry['left_phosphate'],'yes')
        marker=next(f for f in plan.product.features if f.name=='Direct donor body')
        self.assertEqual(plan.product.seq[marker.start:marker.end],parts[1].source.seq[parts[1].source.features[0].start:parts[1].source.features[0].end])
        self.assertEqual(prepared_document(plan,2).chemistry['left_phosphate'],'no');self.assertEqual(prepared_document(plan,2,digested=True).chemistry['left_phosphate'],'yes')

    def test_origin_rotation_and_native_history_preserve_every_actual_preparation(self):
        from core.file_io.project import read_project,write_project
        parts,raw=fixture();plan=plan_mixed(parts,origin=100);self.assertEqual(plan.product.seq,raw[100:]+raw[:100]);link_history(plan,plan.product)
        validate_history(plan.product._saved_provenance);nodes=plan.product._saved_provenance['nodes'];self.assertEqual(sum(n['kind']=='pcr' for n in nodes),1);self.assertEqual(len(nodes[-1]['parents']),3)
        for i in (0,1):self.assertTrue(any(unpack_snapshot(n['snapshot']).seq==parts[i].source.seq for n in nodes))
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'mixed.gge';write_project(plan.product,path,[]);loaded,_=read_project(path)
        self.assertEqual(loaded.file_metadata['golden_gate_mixed']['overhangs'],plan.overhangs);self.assertEqual(loaded._saved_provenance,plan.product._saved_provenance)

    def test_fixed_ends_incompatible_neighbors_and_ambiguous_requests_reject(self):
        parts,_=fixture()
        with self.assertRaisesRegex(ValueError,'fixes'):plan_mixed(parts,overhangs=['AAAA','CGAG','AATG'])
        bad=flanked(dna(900,90),left='AGTC',right='AATG')
        with self.assertRaisesRegex(ValueError,'do not match'):plan_mixed(parts[:2]+[MixedComponent(bad,'digest')])
        for changed in (replace(parts[2],preparation='invalid'),replace(parts[1],source=Sequence(seq='N'*80,topology='linear'))):
            with self.assertRaises(ValueError):plan_mixed([parts[0],changed])
        single=parts[1].source.clone();single.file_metadata['strandedness']='single'
        with self.assertRaisesRegex(ValueError,'double-stranded'):plan_mixed([parts[0],MixedComponent(single,'digest')])

    def test_a_recognition_site_recreated_at_a_fusion_is_rejected(self):
        parts,_=fixture();body=dna(902,99)+'G'
        direct=flanked(body,right='GTCT');pcr=Sequence(name='Recutting junction',seq='C'+dna(901,89),topology='linear')
        with self.assertRaisesRegex(ValueError,'recreates'):plan_mixed([parts[0],MixedComponent(direct,'digest'),MixedComponent(pcr,'pcr')])

    def test_methylation_remains_unknown_unless_every_contributor_supports_no(self):
        parts,_=fixture();self.assertEqual(plan_mixed(parts).product.chemistry['dam'],'unknown')
        for c in parts[:2]:c.source.chemistry['dam']='no'
        self.assertEqual(plan_mixed(parts).product.chemistry['dam'],'no')
        parts[0].source.chemistry['dam']='yes';self.assertEqual(plan_mixed(parts).product.chemistry['dam'],'unknown')

    def test_all_direct_assembly_retains_source_oligos_and_has_no_pcr_nodes(self):
        vector,donor,backbone,_=vector_fixture();direct=flanked(donor.seq,right='AATG');plan=plan_mixed([MixedComponent(vector,'digest',True),MixedComponent(direct,'digest')])
        self.assertEqual(plan.product.seq,backbone+donor.seq);self.assertEqual(plan.primers,[]);link_history(plan,plan.product)
        self.assertFalse(any(n['kind']=='pcr' for n in plan.product._saved_provenance['nodes']));self.assertTrue(any(p.name=='Retained donor oligo' for p in plan.product.primers))

class MixedGoldenGateUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dispose(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def tool(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import GoldenGateTab
        from PySide6.QtCore import Qt
        parts,raw=fixture();core=CoreEngine();core.set_sequence(parts[0].source);tool=GoldenGateTab(core=core);self.addCleanup(self.dispose,tool)
        tool._enzyme_combo.clear();tool._enzyme_combo.addItem('BsaI');tool.activate_mode(1)
        for row,c in enumerate(parts[1:]):
            if row>=tool._table.rowCount():tool._add_row()
            tool._table.item(row,0).setText(c.source.name);tool._table.item(row,1).setText(c.source.seq)
            tool._table.item(row,1).setData(Qt.UserRole,dict(sequence=c.source.seq,source=c.source.to_dict(),chemistry=c.source.chemistry,gg_preparation=c.preparation))
        tool._table.setCurrentCell(0,0);tool._preview_fragment();origin=digest_vector(parts[0].source).original_origin
        return tool,parts,raw[origin:]+raw[:origin]
    def ready(self,w):
        w._workflow.preview();self.assertIsNotNone(w._workflow._product,w._result.toPlainText());return w._workflow._product


    def test_unfocused_preparation_wheel_preserves_ready_product_and_source(self):
        from tests.test_form_wheel_guard import wheel
        w,_,_=self.tool();w._table.setCurrentCell(1,0);product=self.ready(w)
        before=copy.deepcopy(w.core.sequence.to_dict());w._workflow.tabs.setCurrentIndex(1);w.resize(1100,760);w.show();w.activateWindow()
        from PySide6.QtTest import QTest
        self.assertTrue(QTest.qWaitForWindowActive(w,1500))
        w._workflow.name.setFocus();self.app.processEvents()
        control=w.mixed.preparation;self.assertFalse(control.hasFocus());self.assertEqual(control.currentIndex(),0)
        self.assertTrue(hasattr(control,'_gge_wheel_guard'));wheel(control)
        self.assertEqual(control.currentIndex(),0);self.assertIs(w._workflow._product,product)
        self.assertEqual(w.core.sequence.to_dict(),before)
        control.setFocus();self.app.processEvents();self.assertTrue(control.hasFocus());wheel(control)
        self.assertEqual(control.currentIndex(),1);self.assertIsNone(w._workflow._product)

    def test_stages_keep_vector_features_and_design_only_the_selected_pcr_donor(self):
        w,parts,expected=self.tool();before=copy.deepcopy(w.core.sequence.to_dict());product=self.ready(w)
        self.assertEqual(product.seq,expected);self.assertEqual(w._primers.rowCount(),2);self.assertEqual([len(p) for p in w._scarless_plan.primer_pairs],[0,0,2])
        self.assertEqual(w._workflow.vector_map.sequence.seq,parts[0].source.seq);self.assertTrue(w._workflow.vector_map.sequence.features);self.assertEqual(w.core.sequence.to_dict(),before)
        self.assertEqual(w.mixed.preparation.currentIndex(),1);w._table.setCurrentCell(1,0);self.assertEqual(w.mixed.preparation.currentIndex(),0)

    def test_row_move_keeps_preparation_with_the_source(self):
        w,parts,_=self.tool();w._table.setCurrentCell(0,0);w._move(1)
        self.assertEqual(w._table.item(1,0).text(),parts[1].source.name);self.assertEqual(w.mixed.preparation_at(1),'digest');self.assertEqual(w.mixed.preparation.currentIndex(),1)

    def test_direct_source_selection_is_inspection_and_never_trims_the_loaded_fragment(self):
        from PySide6.QtCore import Qt
        w,parts,_=self.tool();item=w._table.item(0,1);before=copy.deepcopy(item.data(Qt.UserRole));w._select_gg_region(20,50)
        self.assertEqual(item.data(Qt.UserRole),before);self.ready(w);self.assertEqual(w._scarless_plan.mixed_plan.components[1].source.seq,parts[1].source.seq)

    def test_prepared_inspector_shows_actual_direct_input_and_digest(self):
        from unittest.mock import patch
        from PySide6.QtWidgets import QDialog,QTabWidget
        w,parts,_=self.tool();self.ready(w);seen=[]
        def inspect(dialog):
            tabs=dialog.layout().itemAt(0).widget();self.assertIsInstance(tabs,QTabWidget)
            seen.append((tabs.tabText(0),tabs.widget(0).map.sequence.seq,tabs.widget(1).map.sequence.seq));return QDialog.Rejected
        with patch.object(QDialog,'exec',inspect):w._inspect_gg_prepared(1)
        self.assertEqual(seen,[('Input Fragment',parts[1].source.seq,w._scarless_plan.mixed_plan.digested[1].insert)])

    def test_cancelled_overhang_review_preserves_the_ready_product_and_fixed_fields(self):
        from unittest.mock import patch
        from PySide6.QtWidgets import QDialog,QLineEdit
        w,_,_=self.tool();product=self.ready(w);seen=[]
        def inspect(dialog):
            fields=dialog.findChildren(QLineEdit);seen.extend(f.isReadOnly() for f in fields);return QDialog.Rejected
        with patch.object(QDialog,'exec',inspect):w._adjust_gg_overhangs()
        self.assertEqual(seen,[True,True,True]);self.assertIs(w._workflow._product,product);self.assertIsNone(w.mixed.overhangs)

    def test_preparation_change_invalidates_product_and_cannot_revive_stale_annotations(self):
        from PySide6.QtCore import Qt
        w,parts,_=self.tool();self.ready(w);w._table.setCurrentCell(0,0);w._table.item(0,1).setText(dna(1005,120));w.mixed.preparation.setCurrentIndex(0)
        self.assertIsNone(w._workflow._product);metadata=w._table.item(0,1).data(Qt.UserRole);self.assertNotIn('source',metadata)
        self.assertEqual(w._fragment_source(0).features,[]);self.assertEqual(w.mixed.preparation_at(0),'pcr')

    def test_pcr_source_overlays_show_real_binding_and_raised_nonmatching_tails(self):
        from core.primer_duplex import primer_duplex
        w,_,_=self.tool();self.ready(w);w._table.setCurrentCell(1,0);w._preview_fragment();source=w._workflow.fragment_map.sequence
        self.assertEqual(len(source.primers),2)
        for p in source.primers:
            bases=primer_duplex(source,p);self.assertTrue(any(b.state=='unpaired' for b in bases));self.assertFalse(any(b.state=='mismatch' for b in bases))

    def test_assembly_history_contains_only_the_actual_pcr_step(self):
        w,_,_=self.tool();self.ready(w);result=[];w.product_ready.connect(lambda p,r:result.append(p));w._workflow.assemble()
        nodes=result[0]._saved_provenance['nodes'];self.assertEqual(sum(n['kind']=='pcr' for n in nodes),1);self.assertEqual(len(nodes[-1]['parents']),3)

    def test_all_direct_product_review_hides_empty_pcr_controls_and_restores_them_after_edit(self):
        from PySide6.QtCore import Qt
        w,parts,_=self.tool();w._table.removeRow(1);source=flanked(parts[1].source.seq[15:-15],right='AATG')
        w._table.item(0,1).setText(source.seq);w._table.item(0,1).setData(Qt.UserRole,dict(sequence=source.seq,source=source.to_dict(),gg_preparation='digest'))
        self.ready(w);self.assertEqual(w._planned_primers,[]);self.assertTrue(w._primers.isHidden());self.assertTrue(w._choose_gg_primers_button.isHidden())
        w._table.item(0,1).setText(source.seq+'A');self.assertIsNone(w._workflow._product);self.assertFalse(w._choose_gg_primers_button.isHidden())

    def test_file_loading_reuses_blank_rows_and_recognizes_existing_digest_sites(self):
        from unittest.mock import patch
        from core.file_io.project import write_project
        w,parts,_=self.tool()
        for row in range(w._table.rowCount()):w._table.item(row,1).setText('')
        with tempfile.TemporaryDirectory() as temp:
            paths=[]
            for i,c in enumerate(parts[1:]):
                path=Path(temp)/f'part{i}.gge';write_project(c.source,path,[]);paths.append(str(path))
            with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=(paths,'')):w._load_files()
        self.assertEqual(w._table.rowCount(),2);self.assertEqual(w._table.item(0,1).text(),parts[1].source.seq);self.assertEqual(w.mixed.preparation_at(0),'digest');self.assertEqual(w.mixed.preparation_at(1),'pcr')

    def test_full_fragment_list_rejects_import_without_overwriting_last_row(self):
        from unittest.mock import patch
        from core.file_io.project import write_project
        w,parts,_=self.tool()
        while w._table.rowCount()<30:w._add_row()
        for row in range(w._table.rowCount()):w._table.item(row,1).setText(dna(row+1200,80))
        before=[w._table.item(row,1).text() for row in range(30)]
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/'one.gge';write_project(parts[1].source,path,[])
            with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=([str(path)],'')),patch('PySide6.QtWidgets.QMessageBox.warning') as warning:w._load_files()
        self.assertTrue(warning.called);self.assertEqual([w._table.item(row,1).text() for row in range(30)],before)

    def test_packaged_mixed_checks_also_run_in_source(self):
        from core.golden_gate_mixed_smoke import run
        from PySide6.QtWidgets import QWidget
        parent=QWidget();self.addCleanup(self.dispose,parent);self.assertEqual(len(run(parent)),2)

if __name__=='__main__':unittest.main()
