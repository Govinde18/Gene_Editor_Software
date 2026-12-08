"""Product-sequence oracle and literal PCR evidence for scarless junctions."""
import copy,random,unittest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from cloning.golden_gate import GoldenGateAssembly
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES,normalized_settings
from cloning.golden_gate_scarless import plan_scarless,choose_junctions,junction_candidates


def dna(seed,n=100):return ''.join(random.Random(seed).choices('ACGT',k=n))


class ScarlessGoldenGateTests(unittest.TestCase):
    def sources(self,seed=1,count=3):
        return [Sequence(name=f'Part {i+1}',seq=dna(seed*100+i),topology='linear',
            features=[Feature(name=f'CDS {i}',start=4,end=88,type='CDS')],
            primers=[Primer(name='Existing',sequence=dna(seed*100+i)[20:40],start=20,end=40)]) for i in range(count)]

    def test_exact_circular_and_linear_products_across_supported_geometries(self):
        cases=0
        for enzyme in GOLDEN_GATE_ENZYMES:
            for circular in (False,True):
                # Random DNA is deliberately regenerated if it contains an
                # internal recognition site; no biological input is modified.
                for seed in range(1,101):
                    sources=self.sources(seed)
                    try:plan=plan_scarless(sources,enzyme,circular=circular)
                    except ValueError:continue
                    break
                else:self.fail(f'No fixture prepared for {enzyme}, circular={circular}')
                with self.subTest(enzyme=enzyme,circular=circular):
                    self.assertEqual(plan.product.seq,''.join(s.seq for s in sources))
                    self.assertEqual(plan.product.is_circular,circular)
                    self.assertEqual(len(plan.product.features),3);self.assertEqual(len(plan.product.primers),9)
                    self.assertEqual(len(plan.junctions),3 if circular else 2)
                    for i,((name,amplicon),(a,b)) in enumerate(zip(plan.prepared,plan.trims)):
                        f,r=plan.primers[2*i:2*i+2];core=sources[i].seq[a:b]
                        self.assertEqual(amplicon,f.overlap_region+core+reverse_complement(r.overlap_region))
                        self.assertTrue(core.startswith(f.annealing_region));self.assertTrue(core.endswith(reverse_complement(r.annealing_region)))
                        for p in (f,r):self.assertEqual(p.sequence,p.overlap_region+p.annealing_region)
                    result=GoldenGateAssembly(enzyme).simulate(plan.prepared,circular)
                    self.assertTrue(result.success,result.issues)
                    observed=result.assembled_sequence
                    if circular:k=plan.junctions[-1][0];observed=observed[k:]+observed[:k]
                    self.assertEqual(observed,plan.product.seq);cases+=1
        self.assertGreaterEqual(cases,18)

    def test_every_allowed_overhang_position_keeps_exact_product_and_features(self):
        sources=self.sources(3,2);expected=''.join(s.seq for s in sources)
        successful=[]
        for offset in range(5):
            try:plan=plan_scarless(sources,offsets=[offset,None])
            except ValueError:continue
            self.assertEqual(plan.product.seq,expected)
            self.assertEqual(plan.junctions[0][0],offset)
            for i,f in enumerate(plan.product.features):
                self.assertEqual(plan.product.seq[f.start:f.end],sources[i].seq[4:88])
            successful.append(offset)
        self.assertGreaterEqual(len(successful),3)

    def test_sources_names_duplicate_records_and_native_roundtrip_are_preserved(self):
        sources=self.sources(3);sources[1].name=sources[0].name;before=copy.deepcopy([s.to_dict() for s in sources])
        plan=plan_scarless(sources);restored=Sequence.from_dict(plan.product.to_dict())
        self.assertEqual(restored.to_dict(),plan.product.to_dict())
        self.assertEqual([s.to_dict() for s in sources],before)
        self.assertEqual(len(restored.history_colors),3)
        self.assertEqual(restored.file_metadata['golden_gate_scarless']['offsets'],[k for k,s in plan.junctions])

    def test_single_fragment_circularization_and_linear_pcr_preserve_every_base(self):
        for circular in (False,True):
            source=self.sources(5,1)
            plan=plan_scarless(source,circular=circular)
            self.assertEqual(plan.product.seq,source[0].seq)
            self.assertEqual(len(plan.junctions),int(circular))
            self.assertEqual(len(plan.primers),2)

    def test_ambiguous_repetitive_and_incompatible_requested_junctions_fail(self):
        with self.assertRaisesRegex(ValueError,'unambiguous'):plan_scarless([Sequence(seq='N'*100)])
        with self.assertRaisesRegex(ValueError,'unique'):choose_junctions(['A'*100]*3,4,True)
        with self.assertRaisesRegex(ValueError,'self-complementary'):choose_junctions(['A'*96+'ATAT','ATAT'+'C'*96],4,False,[4])
        with self.assertRaisesRegex(ValueError,'one overhang position'):plan_scarless(self.sources(),offsets=[1])

    def test_fusion_creating_new_recognition_site_is_rejected(self):
        sources=self.sources(7,2);sources[0].seq=sources[0].seq[:-3]+'GGT';sources[1].seq='CTC'+sources[1].seq[3:]
        with self.assertRaisesRegex(ValueError,'recognition site|additional'):plan_scarless(sources,circular=False)

    def test_pcr_options_change_preparation_without_changing_product(self):
        sources=self.sources(3)
        a=plan_scarless(sources,clamp='GC',target_tm=55)
        b=plan_scarless(sources,clamp='GCGCGCGCG',target_tm=65,max_anneal=40)
        self.assertEqual(a.product.seq,b.product.seq);self.assertNotEqual(a.primers[0].sequence,b.primers[0].sequence)
        self.assertIn('unavailable',a.report);self.assertNotIn('Fusion overhang bases are added',a.report)

    def test_enzyme_settings_reject_unusable_catalogue_entries(self):
        settings=normalized_settings({'enzymes':['PaqCI','PaqCI','EcoRI',1],'default':'EcoRI'})
        self.assertEqual(settings,dict(enzymes=['PaqCI'],default='PaqCI'))
        self.assertIn('BsaI',normalized_settings({'enzymes':[]})['enzymes'])
        self.assertIn('BsaI',normalized_settings({'enzymes':'BsaI'})['enzymes'])
        for name in ('PaqCI','Esp3I','AarI','BspQI'):self.assertIn(name,GOLDEN_GATE_ENZYMES)

    def test_overlapping_recognition_sites_are_not_skipped(self):
        engine=GoldenGateAssembly('BtgZI')
        sites=engine.find_cut_sites('GCGATGCGATG'+'A'*30)
        self.assertEqual([s.position for s in sites if s.strand==1],[16,21])

    def test_rotated_product_keeps_annotation_dna_and_planned_primer_bonds(self):
        from core.primer_duplex import primer_duplex
        sources=self.sources(3);expected=''.join(s.seq for s in sources)
        plan=plan_scarless(sources,origin=37)
        self.assertEqual(plan.product.seq,expected[37:]+expected[:37])
        for source,feature in zip(sources,plan.product.features):
            parts=feature.parts or [(feature.start,feature.end)]
            self.assertEqual(''.join(plan.product.seq[a:b] for a,b in parts),source.seq[4:88])
        for primer in plan.product_primers:self.assertFalse(any(b.state=='mismatch' for b in primer_duplex(plan.product,primer)))

if __name__=='__main__':unittest.main()
