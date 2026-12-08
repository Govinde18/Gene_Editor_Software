"""Planner-supplied junction coordinates, circular context and guarded UI navigation."""
import os,random,copy,unittest
from pathlib import Path
from tempfile import TemporaryDirectory
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.assembly_junctions import attach_junctions,read_junctions,junction_context
from cloning.gibson_plan import plan_gibson
from cloning.homology import plan_homology


def dna(seed=17017,n=400):
    r=random.Random(seed);return ''.join(r.choice('ACGT') for _ in range(n))


class JunctionModelTests(unittest.TestCase):
    def test_gibson_replacement_and_repeated_sequences_keep_declared_positions(self):
        v=Sequence(name='Vector',seq='A'*400,topology='circular');p=plan_gibson(v,[('same','A'*80),('same','A'*90)],100,140).product
        rows=read_junctions(p)['junctions'];self.assertEqual([r['boundary'] for r in rows],[100,180,270]);self.assertEqual(junction_context(p,1)['ranges'],[[160,200]])
    def test_all_homology_modes_use_product_coordinates_including_prepared_vector(self):
        v=Sequence(name='v',seq=dna(),topology='circular')
        for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
            p=plan_homology(v,[('i',dna(2,80))],50,90,method=method).product;self.assertEqual([r['boundary'] for r in read_junctions(p)['junctions']],[50,130])
        v.topology='linear';p=plan_homology(v,[('i',dna(2,80))],400,method='NEBuilder HiFi').product;self.assertEqual([r['boundary'] for r in read_junctions(p)['junctions']],[400,0])
    def test_circular_and_short_product_context_never_duplicates_bases(self):
        p=Sequence(seq=dna(n=40),topology='circular');attach_junctions(p,[('a','b',40,'closing')]);ctx=junction_context(p,0,20)
        self.assertEqual(ctx['ranges'],[[20,40],[0,20]]);self.assertEqual(ctx['sequence'],p.seq[20:]+p.seq[:20]);self.assertIn('circular closure',ctx['text'])
        tiny=Sequence(seq='ACGTACG',topology='circular');attach_junctions(tiny,[('a','b',0,'closing')]);self.assertEqual(len(junction_context(tiny,0,100)['sequence']),7)
    def test_linear_boundaries_clip_at_ends(self):
        p=Sequence(seq=dna(n=50),topology='linear');attach_junctions(p,[('a','b',0,'left'),('a','b',50,'right')]);self.assertEqual(junction_context(p,0)['ranges'],[[0,20]]);self.assertEqual(junction_context(p,1)['ranges'],[[30,50]])
    def test_golden_gate_shared_overhang_positions_and_linear_order(self):
        from cloning.golden_gate import GoldenGateAssembly
        seq='GGTCTCAAATGCCGCGTAATGAGAGACC';result=GoldenGateAssembly('BsaI').simulate([('part',seq)],circular=True);self.assertTrue(result.success,result.issues)
        p=result.to_sequence();self.assertEqual(read_junctions(p)['junctions'][0]['boundary'],0)
        from cloning.golden_gate import GGFragment,GoldenGateResult
        fragments=[GGFragment('one','','AAAACCCC','AAAA','CCCC'),GGFragment('two','','CCCCGGGG','CCCC','GGGG')]
        result=GoldenGateResult(True,'AAAACCCCGGGG',fragments,['one','two']);p=result.to_sequence(circular=False);self.assertEqual([r['boundary'] for r in read_junctions(p)['junctions']],[4])
    def test_tail_topo_restriction_and_gateway_boundaries(self):
        from cloning.tail_cloning import plan_tail_cloning
        from cloning.topo import plan_topo
        from cloning.restriction_plan import digest_choices,selected_product
        v=Sequence(name='v',seq=dna(),topology='circular');insert=dna(2,80)
        for method in ('TA','GC'):
            p,_=plan_tail_cloning(v,insert,50,method);self.assertEqual([r['boundary'] for r in read_junctions(p)['junctions']],[51,131])
        linear=Sequence(name='v',seq=dna(),topology='linear');p,_,_=plan_topo(linear,insert,activated=True);self.assertEqual([r['boundary'] for r in read_junctions(p)['junctions']],[400,0])
        vector=Sequence(name='v',seq='GAATTC'+dna(3,80)+'GAATTC'+dna(4,140),topology='circular');backbone=digest_choices(vector.seq,True,['EcoRI'])[0];fragment=digest_choices('TTTTGAATTC'+insert+'GAATTCTTTT',False,['EcoRI'])[0];p,_=selected_product(vector,backbone,fragment);self.assertEqual([r['boundary'] for r in read_junctions(p)['junctions']],[backbone.size,0])
        from test_expanded_cloning import gateway_sources
        from cloning.gateway import plan_gateway
        vector,donor,*_=gateway_sources();p,_,_=plan_gateway(vector,donor,'BP');self.assertEqual(len(read_junctions(p)['junctions']),2)
    def test_inconsistent_metadata_and_changed_products_are_rejected(self):
        p=Sequence(seq=dna(),topology='circular');attach_junctions(p,[('a','b',20,'evidence')]);before=copy.deepcopy(p.file_metadata);p.seq='N'+p.seq[1:]
        with self.assertRaises(ValueError):junction_context(p,0)
        p.seq=dna();p.file_metadata=before;p.file_metadata['assembly_junctions']['junctions'][0]['boundary']=True
        with self.assertRaises(ValueError):read_junctions(p)
        empty=Sequence(seq='');self.assertIsNone(read_junctions(empty))
        with self.assertRaises(ValueError):attach_junctions(empty,[])
    def test_native_and_recovery_preserve_junction_evidence(self):
        from core.file_io.project import write_project,read_project
        from core.recovery import decode_recovery
        p=plan_gibson(Sequence(seq=dna(),topology='circular'),[('i',dna(2,80))],0).product;data=read_junctions(p)
        with TemporaryDirectory() as folder:
            path=Path(folder)/'assembly.gge';write_project(p,path,[]);self.assertEqual(read_junctions(read_project(path)[0]),data)
        recovered=decode_recovery(dict(format='govinde-recovery',version=1,kind='dna',payload=p.to_dict()));self.assertEqual(read_junctions(recovered),data)


class JunctionUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def panel(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        from PySide6.QtCore import QCoreApplication,QEvent
        core=CoreEngine();core.set_sequence(Sequence(name='Synthetic vector',seq=dna(),topology='circular'));panel=CloningPanel(core);panel.resize(1150,800);g=panel._gibson;g._insert.text.setPlainText(dna(2,100));g._workflow.preview();self.assertIsNotNone(g._workflow._product,g._result.toPlainText())
        def clean():panel.close();panel.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
        self.addCleanup(clean);return core,panel,g._workflow
    def test_junction_row_selects_exact_flanks_without_invalidating_product(self):
        core,p,w=self.panel();product=w._product;w.junctions.selectRow(0);viewer=w.previews[-1].viewer;self.assertIsNotNone(viewer);self.assertEqual([tuple(r) for r in viewer.get_selected_ranges()],[(480,500),(0,20)]);self.assertIs(w._product,product);self.assertTrue(w.assemble_button.isEnabled())
        self.assertEqual(w.junctions.item(1,3).text(),'before 101')
    def test_next_previous_wrap_and_flank_change_is_display_only(self):
        _,p,w=self.panel();product=w._product;w.step_junction(1);self.assertEqual(w.junctions.currentRow(),0);w.step_junction(1);self.assertEqual(w.junctions.currentRow(),1);w.step_junction(1);self.assertEqual(w.junctions.currentRow(),0);w.step_junction(-1);self.assertEqual(w.junctions.currentRow(),1)
        w.junction_flank.setValue(10);self.assertIs(w._product,product);self.assertEqual([tuple(r) for r in w.previews[-1].viewer.get_selected_ranges()],[(90,110)])
    def test_copy_and_product_notes_retain_coordinate_backed_context(self):
        _,p,w=self.panel();w.junctions.selectRow(0);w.copy_selected_junction();text=self.app.clipboard().text();self.assertIn('circular closure',text);self.assertIn('Product SHA-256',text);self.assertIn('Assembly boundary review',w._product.comments)
        emitted=[];p._gibson.product_ready.disconnect();p._gibson.product_ready.connect(lambda *args:emitted.append(args));w.assemble();self.assertIsNotNone(read_junctions(emitted[0][0]));self.assertIn('Assembly boundary review',emitted[0][0].comments)
    def test_direct_source_change_blocks_navigation_copy_and_assembly(self):
        core,p,w=self.panel();w.junctions.selectRow(0);core.sequence.seq='N'+core.seq_str[1:];self.app.clipboard().setText('preserve');w.copy_selected_junction();self.assertIsNone(w._product);self.assertFalse(w.assemble_button.isEnabled());self.assertEqual(self.app.clipboard().text(),'preserve');self.assertIn('changed',w.status.text())
    def test_product_change_and_input_edits_clear_stale_coordinates(self):
        _,p,w=self.panel();w._product.seq='N'+w._product.seq[1:];w.step_junction(1);self.assertEqual(w.junctions.rowCount(),0);self.assertFalse(w.next_junction.isEnabled())
        w.preview();w._product.topology='linear';w.assemble();self.assertIsNone(w._product)
        w.preview();w._product.file_metadata['assembly_junctions']['junctions'][0]['boundary']=99;w.assemble();self.assertIsNone(w._product)
        p._gibson._workflow.preview();self.assertTrue(w.next_junction.isEnabled());p._gibson._overlap.setValue(21);self.assertEqual(w.junctions.rowCount(),0);self.assertFalse(w.copy_junction.isEnabled())
    def test_legacy_products_without_coordinates_do_not_guess_junction_positions(self):
        _,p,w=self.panel();product=Sequence(seq=dna(3,100),topology='circular')
        def simulate():p._gibson._last=(product,'Legacy proposal');p._gibson._junction_data=[('a','b','AAAA')]
        from unittest.mock import patch
        with patch.object(p._gibson,'_simulate',side_effect=simulate):w.preview()
        self.assertEqual(w.junctions.rowCount(),1);self.assertFalse(w.next_junction.isEnabled());self.assertIsNone(w.junctions.item(0,3));self.assertTrue(w.assemble_button.isEnabled())


if __name__=='__main__':unittest.main()
