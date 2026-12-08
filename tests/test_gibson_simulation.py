import copy,random,unittest
from Bio.Seq import Seq
from core.sequence import Sequence
from core.features import Feature
from core.experiment_history import validate_history,unpack_snapshot
from cloning.gibson_simulation import GibsonComponent,simulate_gibson,link_gibson_history

def dna(seed,n=140):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
def component(seed,pcr=True,n=140):return GibsonComponent(Sequence(name=f'part {seed}',seq=dna(seed,n),topology='linear'),pcr)

class GibsonSimulationTests(unittest.TestCase):
    def test_existing_overlap_warns_in_template_mode_without_silently_trimming(self):
        x,y=dna(903,20),dna(904,20)
        sources=[Sequence(name='vector',seq=x+dna(901,100)+y),Sequence(name='insert',seq=y+dna(902,100)+x)]
        before=[s.to_dict() for s in sources]
        template=simulate_gibson([GibsonComponent(s,True) for s in sources])
        direct=simulate_gibson([GibsonComponent(s,False) for s in sources])
        self.assertEqual(len(template.product),280)
        self.assertEqual(len(direct.product),240)
        self.assertEqual(sum('inputs already share 20 terminal bases' in w for w in template.warnings),2)
        self.assertFalse(any('inputs already share' in w for w in direct.warnings))
        self.assertIn('280 input bases + 40 preparation-added bases − 40 shared overlap bases = 280 bp',template.report())
        self.assertIn('280 input bases + 0 preparation-added bases − 40 shared overlap bases = 240 bp',direct.report())
        self.assertEqual([s.to_dict() for s in sources],before)
        self.reconstruct(template);self.reconstruct(direct)

    def reconstruct(self,plan):
        prepared=[];cursor=0
        for c in plan.components:
            if not c.pcr:prepared.append(c.source.seq);continue
            f,r=plan.primers[cursor:cursor+2];cursor+=2
            self.assertTrue(c.source.seq.startswith(f.annealing_region))
            self.assertTrue(c.source.seq.endswith(str(Seq(r.annealing_region).reverse_complement())))
            prepared.append(f.overlap_region+c.source.seq+str(Seq(r.overlap_region).reverse_complement()))
        self.assertEqual(prepared,plan.pcr_products)
        result=prepared[0]
        for (_,_,shared),fragment in zip(plan.junctions,prepared[1:]):
            self.assertTrue(result.endswith(shared));self.assertTrue(fragment.startswith(shared));result+=fragment[len(shared):]
        if plan.product.is_circular:
            closing=plan.junctions[-1][2];self.assertTrue(result.startswith(closing));self.assertTrue(result.endswith(closing));result=result[:-len(closing)]
            self.assertEqual(len(result),len(plan.product));self.assertIn(result,plan.product.seq*2)
        else:self.assertEqual(result,plan.product.seq)
    def test_all_pcr_allocations_linear_and_circular(self):
        for circular in (False,True):
            for split in (False,True):
                parts=[component(i) for i in (11,12,13)];before=[copy.deepcopy(c.source.to_dict()) for c in parts]
                p=simulate_gibson(parts,circular=circular,split=split,overlap_tm=48)
                self.reconstruct(p);self.assertEqual(p.product.seq,''.join(c.source.seq for c in parts))
                self.assertEqual([c.source.to_dict() for c in parts],before);self.assertTrue(all(t>=48 for t in p.overlap_temperatures))
    def test_opened_vector_and_ordered_insert_product_origin(self):
        original=dna(9,500);a,b=75,140;backbone=Sequence(name='vector',seq=original[b:]+original[:a])
        parts=[GibsonComponent(backbone,False,vector=True),component(10),component(11)]
        p=simulate_gibson(parts,origin=len(original)-b,overlap_tm=48)
        self.assertEqual(p.product.seq,original[:a]+parts[1].source.seq+parts[2].source.seq+original[b:]);self.reconstruct(p)
    def test_direct_overlaps_are_consumed_once_including_single_circular_fragment(self):
        shared=dna(1,25);body=dna(2,180)
        c=GibsonComponent(Sequence(seq=shared+body+shared,name='direct'),False)
        p=simulate_gibson([c],overlap=20)
        self.assertEqual(p.product.seq,shared+body);self.assertFalse(p.primers);self.reconstruct(p)
    def test_direct_and_pcr_neighbours_do_not_invent_direct_fragment_tails(self):
        for order in ([False,True,True],[True,False,True],[True,True,False]):
            parts=[component(20+i,mode) for i,mode in enumerate(order)]
            p=simulate_gibson(parts,split=True);self.reconstruct(p)
            for c,prepared in zip(parts,p.pcr_products):
                if not c.pcr:self.assertEqual(prepared,c.source.seq)
    def test_incompatible_direct_fragments_fail_instead_of_concatenating(self):
        with self.assertRaisesRegex(ValueError,'no compatible overlap'):simulate_gibson([component(3,False),component(4,False)])
    def test_per_junction_tm_and_length_targets(self):
        p=simulate_gibson([component(30),component(31)],junction_lengths=[21,30],junction_tms=[45,55])
        self.assertGreaterEqual(len(p.junctions[0][2]),21);self.assertGreaterEqual(len(p.junctions[1][2]),30)
        self.assertGreaterEqual(p.overlap_temperatures[1],55);self.reconstruct(p)
    def test_unattainable_tm_and_invalid_parameters_fail(self):
        parts=[GibsonComponent(Sequence(seq='A'*100)),GibsonComponent(Sequence(seq='T'*100))]
        with self.assertRaises(ValueError):simulate_gibson(parts,overlap_tm=80)
        for kwargs in (dict(junction_lengths=[20,20]),dict(overlap_tm=float('nan')),dict(target_tm=float('inf')),dict(circular=False)):
            with self.assertRaises(ValueError):simulate_gibson([component(4)],**kwargs)
    def test_added_site_bases_are_primer_tails_and_not_template_annealing(self):
        parts=[component(2,False),component(3)];parts[1].added_prefix='GAATTC';parts[1].added_suffix='GGATCC'
        p=simulate_gibson(parts);self.reconstruct(p)
        self.assertEqual(p.product.seq,parts[0].source.seq+'GAATTC'+parts[1].source.seq+'GGATCC')
        self.assertTrue(p.primers[0].overlap_region.endswith('GAATTC'))
        parts[1].pcr=False
        with self.assertRaisesRegex(ValueError,'requires PCR'):simulate_gibson(parts)
    def test_annotations_and_alternating_history_colors_survive_origin_wrap(self):
        parts=[component(5),component(6)]
        parts[0].source.features=[Feature(name='gene',start=0,end=80,type='CDS')]
        p=simulate_gibson(parts,origin=35)
        self.assertEqual(p.product.features[0].label,'gene');self.assertEqual(len({c['color'] for c in p.product.history_colors}),2)
        self.assertEqual(Sequence.from_dict(p.product.to_dict()).history_colors,p.product.history_colors)
    def test_linked_history_has_restorable_pcr_products_and_ordered_primers(self):
        p=simulate_gibson([component(5,False),component(6)])
        link_gibson_history(p,p.product);h=p.product._saved_provenance;validate_history(h)
        self.assertEqual([n['kind'] for n in h['nodes']],['source','preparation','source','pcr','cloning'])
        pcr=unpack_snapshot(h['nodes'][3]['snapshot']);self.assertEqual(pcr.seq,p.pcr_products[1])
        self.assertEqual([x.sequence for x in pcr.primers],[x.sequence for x in p.primers]);self.assertEqual(len(h['nodes'][-1]['parents']),2)
    def test_prepared_dna_retains_features_shifted_by_the_added_tail(self):
        from cloning.gibson_simulation import prepared_document
        parts=[component(61,False),component(62)]
        parts[1].source.features=[Feature(name='Reporter',start=20,end=90)]
        p=simulate_gibson(parts);prepared=prepared_document(p,1);f=prepared.features[0];offset=len(p.primers[0].overlap_region)
        self.assertEqual((f.start,f.end),(20+offset,90+offset));self.assertEqual(prepared.seq[f.start:f.end],parts[1].source.seq[20:90])

class GibsonWorkspaceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def workspace(self):
        from ui.cloning_panel import GibsonTab
        from core.engine import CoreEngine
        core=CoreEngine();core.set_sequence(Sequence(name='vector',seq=dna(100,500),topology='circular'))
        tool=GibsonTab(core,lambda:None);tool.refresh();self.addCleanup(tool.deleteLater);self.addCleanup(tool.close)
        tool._insert.text.setPlainText(dna(101));return tool
    def test_insert_preview_and_assembly_history_without_source_edits(self):
        t=self.workspace();before=copy.deepcopy(t.core.sequence.to_dict());t._workflow.preview()
        self.assertIsNotNone(t._workflow._product,t._result.toPlainText());self.assertTrue(t._workflow.assemble_button.isEnabled())
        products=[];t.product_ready.connect(lambda p,r:products.append(p));t._workflow.assemble()
        self.assertEqual(products[0]._saved_provenance['nodes'][-1]['kind'],'cloning');self.assertEqual(t.core.sequence.to_dict(),before)
    def test_fragment_preparation_and_names_survive_switching(self):
        t=self.workspace();e=t._insert;e.gibson_pcr.setChecked(False);e.gibson_forward.setText('FirstF')
        t._inserts.add();e.text.setPlainText(dna(102));self.assertTrue(e.gibson_pcr.isChecked())
        t._inserts.list.setCurrentRow(0);self.assertFalse(e.gibson_pcr.isChecked());self.assertEqual(e.gibson_forward.text(),'FirstF')
    def test_free_single_fragment_circularization_and_linear_multiple(self):
        t=self.workspace();t.gibson.set_mode(2);t._workflow.preview()
        self.assertEqual(t._workflow._product.seq,dna(101));self.assertEqual(len(t.gibson.plan.primers),2)
        t._inserts.add();t._insert.text.setPlainText(dna(102));t.gibson.circular.setChecked(False);t._workflow.preview()
        self.assertFalse(t._workflow._product.is_circular);self.assertEqual(t._workflow._product.seq,dna(101)+dna(102))
    def test_input_edits_clear_intermediate_actions(self):
        t=self.workspace();t._workflow.preview();self.assertTrue(t.gibson.inspect_button.isEnabled())
        t._insert.text.setPlainText(dna(109));self.assertIsNone(t.gibson.plan);self.assertFalse(t.gibson.inspect_button.isEnabled())
    def test_options_have_independent_junction_temperatures(self):
        from ui.homology_options_dialog import HomologyOptionsDialog
        t=self.workspace();t.gibson.set_mode(1);d=HomologyOptionsDialog(t);self.addCleanup(d.deleteLater)
        self.assertEqual(d.junctions.rowCount(),3);self.assertEqual(d.junctions.columnCount(),3)
        d.custom_lengths.setChecked(True);d.junctions.cellWidget(1,2).setValue(52)
        self.assertEqual(d.values()['_junction_tms'],'48.0,52.0,48.0')
    def test_restriction_site_restoration_and_removal_are_literal(self):
        t=self.workspace();original='C'*80+'GAATTC'+'C'*200
        t.core.set_sequence(Sequence(seq=original,name='EcoRI vector',topology='circular'));t.refresh()
        t._lin_mode.setCurrentIndex(2);t._enz1.setCurrentText('EcoRI');cut=81;insert=dna(101)
        for left,right in ((0,0),(1,1),(2,2),(1,2),(2,1)):
            t.gibson.left_site.setCurrentIndex(left);t.gibson.right_site.setCurrentIndex(right);t._workflow.preview()
            self.assertIsNotNone(t._workflow._product,t._result.toPlainText())
            a=80 if left==2 else cut;b=86 if right==2 else cut
            expected=original[:a]+('AATTC' if left==1 else '')+insert+('G' if right==1 else '')+original[b:]
            self.assertEqual(t._workflow._product.seq,expected)
        self.assertEqual(t.core.sequence.seq,original)
    def test_repeated_restriction_sites_need_an_explicit_cut(self):
        t=self.workspace();original='C'*80+'GAATTC'+'C'*80+'GAATTC'+'C'*80
        t.core.set_sequence(Sequence(seq=original,topology='circular'));t.refresh();t._lin_mode.setCurrentIndex(2)
        t._workflow.preview();self.assertIsNone(t._workflow._product);self.assertIn('Choose the exact enzyme cut',t._result.toPlainText())
        t.gibson.cut_choices[0].setCurrentIndex(2);t._workflow.preview()
        self.assertIsNotNone(t._workflow._product);self.assertEqual(t._workflow._product.seq,original[:167]+dna(101)+original[167:])
    def test_external_vector_and_reverse_orientation_leave_main_document_intact(self):
        from core.sequence_orientation import orient_sequence
        t=self.workspace();before=copy.deepcopy(t.core.sequence.to_dict());external=Sequence(name='external',seq=dna(110,300),topology='circular')
        t.gibson.vector=external;t.refresh();t._workflow.refresh_sources();self.assertIs(t._workflow.vector_map.sequence,external)
        from ui.homology_options_dialog import HomologyOptionsDialog
        options=HomologyOptionsDialog(t);self.addCleanup(options.deleteLater);self.assertTrue(options.junctions.item(0,0).text().startswith('external →'))
        t.gibson.vector_orientation.setCurrentIndex(1);t._workflow.preview()
        self.assertEqual(t._workflow._product.seq,str(Seq(external.seq).reverse_complement())+dna(101));self.assertEqual(t.core.sequence.to_dict(),before)
    def test_fragment_name_edit_updates_product_and_history_primers(self):
        t=self.workspace();t._workflow.preview();t._insert.gibson_forward.setText('Renamed forward')
        self.assertEqual(t._plan.primers[0].name,'Renamed forward');self.assertEqual(t._plan.product_primers[0].name,'Renamed forward')
        products=[];t.product_ready.connect(lambda p,r:products.append(p));t._workflow.assemble()
        pcr=next(n for n in products[0]._saved_provenance['nodes'] if n['kind']=='pcr')
        self.assertEqual(unpack_snapshot(pcr['snapshot']).primers[0].name,'Renamed forward')
    def test_multi_file_import_is_atomic_when_one_source_fails(self):
        from unittest.mock import patch
        t=self.workspace();before=t._inserts.fragments()
        with patch('ui.gibson_workspace.load_cloning_source',side_effect=[Sequence(seq=dna(120)),ValueError('bad file')]):t.gibson.load_paths(['a.gb','bad.gb'])
        self.assertEqual(t._inserts.fragments(),before);self.assertIn('bad file',t._workflow.status.text())
    def test_diagram_renders_both_themes_and_clears_after_edit(self):
        from ui import theme
        t=self.workspace();original=theme.is_dark();self.addCleanup(theme.set_dark,original)
        for dark in (False,True):
            theme.set_dark(dark);t._workflow.preview();t.gibson.diagram.resize(600,125);t.gibson.diagram.show();self.app.processEvents()
            self.assertFalse(t.gibson.diagram.grab().isNull());self.assertEqual(len(t.gibson.diagram._hits),2)
        t._insert.text.setPlainText(dna(121));self.assertIsNone(t.gibson.diagram.plan)
    def test_narrow_product_controls_fit_without_horizontal_scrolling(self):
        from PySide6.QtWidgets import QScrollArea
        t=self.workspace();t.resize(760,680);t.show();t._workflow.preview();self.app.processEvents()
        controls=t._choose_primers_button.parentWidget()
        scroll=next(s for s in t._workflow.tabs.widget(2).findChildren(QScrollArea) if s.widget() is controls)
        self.assertEqual(scroll.horizontalScrollBar().maximum(),0)
    def test_small_product_map_ticks_do_not_overlap_center_label(self):
        t=self.workspace();t.resize(760,680);t.show();t._workflow.preview();self.app.processEvents();canvas=t._workflow.product_map;canvas.grab()
        self.assertTrue(canvas._circular_tick_label_boxes)
        self.assertTrue(all(not box.intersects(canvas._center_label_rect) for box in canvas._circular_tick_label_boxes))
    def test_fragment_detection_updates_only_the_donor_snapshot(self):
        from unittest.mock import patch
        from ui.feature_library_dialog import FeatureLibraryDialog
        t=self.workspace();before=copy.deepcopy(t.core.sequence.to_dict())
        def apply(dialog):dialog.core.sequence.features.append(Feature(name='Detected donor',start=10,end=30));return 0
        with patch.object(FeatureLibraryDialog,'exec',apply):t.gibson.detect_fragment_features()
        self.assertEqual(t._insert._source_sequence.features[0].name,'Detected donor');self.assertEqual(t._workflow.previews[1].features.rowCount(),1)
        self.assertEqual(t.core.sequence.to_dict(),before)
    def test_fragment_planned_primer_overlays_keep_wrapped_reverse_source_sites(self):
        from core.primers import reverse_complement
        t=self.workspace();source=Sequence(seq=dna(130,300),name='circular donor',topology='circular')
        t._insert.text.setPlainText(source.seq);t._insert._source_sequence=source;before=copy.deepcopy(source.to_dict())
        for reverse in (False,True):
            t._insert.start.setValue(260);t._insert.end.setValue(90);t._insert.orientation.setCurrentIndex(int(reverse));t._workflow.preview()
            overlay=t._workflow.fragment_map.sequence;self.assertEqual(len(overlay.primers),2)
            for p,designed in zip(overlay.primers,t.gibson.plan.primers):
                binding=(source.seq*2)[p.start:p.end];self.assertEqual(reverse_complement(binding) if p.strand<0 else binding,designed.annealing_region)
                self.assertEqual(p.sequence,designed.sequence)
            self.assertEqual(source.to_dict(),before)
    def test_vector_pcr_overlay_has_exact_prepared_end_binding_on_original_vector(self):
        from core.primers import reverse_complement
        t=self.workspace();t._preparation.setCurrentIndex(1);t._lin_pos.setValue(80);before=copy.deepcopy(t.core.sequence.to_dict())
        for reverse in (False,True):
            t.gibson.vector_orientation.setCurrentIndex(int(reverse));t._workflow.preview();overlay=t._workflow.vector_map.sequence
            self.assertEqual(len(overlay.primers),2)
            for p,designed in zip(overlay.primers,t.gibson.plan.primers[:2]):
                binding=(t.core.sequence.seq*2)[p.start:p.end];self.assertEqual(reverse_complement(binding) if p.strand<0 else binding,designed.annealing_region)
            self.assertEqual(t.core.sequence.to_dict(),before)
    def test_generated_primer_names_appear_in_fragment_fields(self):
        t=self.workspace();t._workflow.preview()
        self.assertEqual(t._insert.gibson_forward.text(),t.gibson.plan.primers[0].name);self.assertEqual(t._insert.gibson_reverse.text(),t.gibson.plan.primers[1].name)
    def test_history_preserves_full_input_vector_before_replacement(self):
        t=self.workspace();original=copy.deepcopy(t.core.sequence.to_dict());t._lin_mode.setCurrentIndex(3);t._replace_start.setValue(101);t._replace_end.setValue(200);t._workflow.preview()
        products=[];t.product_ready.connect(lambda p,r:products.append(p));t._workflow.assemble();nodes=products[0]._saved_provenance['nodes']
        self.assertEqual(unpack_snapshot(nodes[0]['snapshot']).to_dict(),original)
        self.assertEqual(nodes[1]['kind'],'preparation');self.assertEqual(nodes[1]['length'],400)
