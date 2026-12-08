"""Intact donor/vector annotations through homology crop, reversal and insertion."""
import copy,random,unittest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.cloning_annotations import transfer_segments
from cloning.gibson_plan import plan_gibson
from cloning.homology import plan_homology

def dna(seed,n):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
def coding(s,f):
    return ''.join(reverse_complement(s.seq[a:b]) if f.strand<0 else s.seq[a:b] for a,b in f.parts or [[f.start,f.end]])
def binding(s,p):
    raw=(s.seq*2)[p.start:p.end]
    return reverse_complement(raw) if p.strand<0 else raw
def vector():
    text=dna(3801,400)
    return Sequence(name='Generated vector',seq=text,topology='circular',features=[
        Feature(name='Prefix',type='CDS',start=10,end=40),Feature(name='Suffix',type='CDS',start=250,end=280),
        Feature(name='Reverse joined',type='CDS',start=10,end=330,strand=-1,parts=[[300,330],[10,40]]),
        Feature(name='Origin joined',type='CDS',start=0,end=400,strand=-1,parts=[[0,15],[380,400]]),
        Feature(name='Interrupted',type='CDS',start=70,end=130)],primers=[
        Primer(name='Prefix oligo',sequence='GGGG'+text[20:40],start=20,end=40),
        Primer(name='Suffix oligo',sequence='CCCC'+reverse_complement(text[250:270]),start=250,end=270,strand=-1),
        Primer(name='Origin oligo',sequence=text[-10:]+text[:10],start=390,end=410),
        Primer(name='Cut oligo',sequence=text[90:110],start=90,end=110)])
def donor():
    text=dna(3802,160)
    p=Primer(name='Duplicate donor oligo',sequence='GGGG'+text[25:45],start=25,end=45)
    return Sequence(name='Generated donor',seq=text,topology='linear',features=[
        Feature(name='Donor forward',type='CDS',start=30,end=90,qualifiers={'codon_start':'2'}),
        Feature(name='Donor reverse joined',type='CDS',start=30,end=140,strand=-1,parts=[[110,140],[30,60]]),
        Feature(name='Trimmed feature',start=5,end=35)],primers=[p,copy.deepcopy(p),
        Primer(name='Donor reverse oligo',sequence='TTTT'+reverse_complement(text[100:125]),start=100,end=125,strand=-1),
        Primer(name='Trimmed oligo',sequence=text[10:30],start=10,end=30)])

class HomologyAnnotationTests(unittest.TestCase):
    def test_selected_reverse_donor_preserves_joined_coding_order_and_original_oligos(self):
        source=donor();before=copy.deepcopy(source.to_dict());prepared=Sequence(seq=reverse_complement(source.seq[20:150]),topology='linear');issues=[]
        counts=transfer_segments(source,prepared,[(20,150,0,-1)],issues=issues)
        self.assertEqual(counts,dict(features=2,primers=3,omitted=2,translation_review=0))
        for feature in prepared.features:
            original=next(f for f in source.features if f.name==feature.name)
            self.assertEqual(coding(prepared,feature),coding(source,original));self.assertEqual(feature.strand,-original.strand)
        self.assertEqual(prepared.features[1].parts,[[10,40],[90,120]])
        for primer in prepared.primers:
            original=next(p for p in source.primers if p.name==primer.name)
            self.assertEqual(primer.sequence,original.sequence);self.assertEqual(binding(prepared,primer),binding(source,original))
        self.assertIsNot(prepared.primers[0],prepared.primers[1]);self.assertEqual(source.to_dict(),before)

    def test_all_homology_families_and_preparations_keep_retained_vector_primers(self):
        source=vector();before=copy.deepcopy(source.to_dict())
        for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
            for prep,allocation in [('Opened vector','Downstream tails'),('PCR amplify vector','Downstream tails'),('PCR amplify vector','Split across primers')]:
                with self.subTest(method=method,prep=prep,allocation=allocation):
                    plan=plan_homology(source,[('Insert',dna(3803,130))],100,140,method=method,preparation=prep,allocation=allocation)
                    self.assertEqual(plan.annotation_counts['vector'],dict(features=4,primers=3,omitted=2,translation_review=0))
                    for p in plan.product.primers:
                        original=next(q for q in source.primers if q.name==p.name)
                        self.assertEqual(p.sequence,original.sequence);self.assertEqual(binding(plan.product,p),binding(source,original))
                    for f in plan.product.features:
                        original=next((g for g in source.features if g.name==f.name),None)
                        if original:self.assertEqual(coding(plan.product,f),coding(source,original))
                    self.assertTrue(any(p.name=='Origin oligo' and p.end>len(plan.product) for p in plan.product.primers))
        self.assertEqual(source.to_dict(),before)

    def test_opening_origin_omits_disrupted_origin_features_and_primers(self):
        source=vector();plan=plan_gibson(source,[('Insert',dna(3803,130))],0)
        self.assertNotIn('Origin joined',[f.name for f in plan.product.features]);self.assertNotIn('Origin oligo',[p.name for p in plan.product.primers])
        self.assertTrue(any('Origin joined' in w for w in plan.warnings));self.assertTrue(any('Origin oligo' in w for w in plan.warnings))

    def test_linear_vector_ends_do_not_invent_an_original_origin_binding_site(self):
        source=vector();source.topology='linear';source.features=[f for f in source.features if f.name!='Origin joined']
        source.primers=[p for p in source.primers if p.name!='Origin oligo']
        plan=plan_homology(source,[('Insert',dna(3803,130))],len(source),method='Gibson')
        self.assertEqual(len(plan.product.primers),len(source.primers))
        for primer in plan.product.primers:self.assertEqual((primer.start,primer.end),next((p.start,p.end) for p in source.primers if p.name==primer.name))

    def test_unchanged_exception_stays_valid_shifted_exception_is_verified_and_remapped(self):
        from smart_tools.translation_exceptions import translated_codons
        text=dna(3804,400);payload='ATGTGATAA';text=text[:10]+payload+text[19:250]+payload+text[259:]
        source=Sequence(seq=text,topology='circular',features=[Feature(name='Unchanged Sec',type='CDS',start=10,end=19,qualifiers={'transl_except':'(pos:14..16,aa:Sec)'}),Feature(name='Shifted Sec',type='CDS',start=250,end=259,qualifiers={'transl_except':'(pos:254..256,aa:Sec)'})])
        plan=plan_homology(source,[('Insert',dna(3803,130))],100,140);kept,shifted=plan.product.features[:2]
        self.assertEqual(''.join(aa for aa,pos in translated_codons(plan.product,kept)),'MU*')
        self.assertEqual(''.join(aa for aa,pos in translated_codons(plan.product,shifted)),'MU*')
        self.assertEqual(shifted.qualifiers['transl_except'],'(pos:344..346,aa:Sec)')
        self.assertEqual(plan.annotation_counts['vector']['translation_review'],0);self.assertTrue(any(w.startswith('Annotation Shifted Sec') and 'Verified' in w for w in plan.warnings))

    def test_reverse_overlapping_join_keeps_verified_programmed_translation(self):
        source=Sequence(seq=dna(3805,80),features=[Feature(name='Programmed join',type='CDS',start=10,end=40,parts=[[10,25],[24,40]],qualifiers={'ribosomal_slippage':''})])
        prepared=Sequence(seq=reverse_complement(source.seq),topology='linear')
        counts=transfer_segments(source,prepared,[(0,len(source),0,-1)])
        self.assertEqual((counts['features'],counts['translation_review']),(1,0));self.assertEqual(coding(source,source.features[0]),coding(prepared,prepared.features[0]))
        from smart_tools.translation_exceptions import translated_codons
        self.assertEqual([aa for aa,pos in translated_codons(source,source.features[0])],[aa for aa,pos in translated_codons(prepared,prepared.features[0])])

    def test_wrong_mapping_raises_before_target_annotation_changes(self):
        source=donor();target=Sequence(seq='A'*130,topology='linear');before=copy.deepcopy(target.to_dict())
        with self.assertRaisesRegex(ValueError,'does not match'):transfer_segments(source,target,[(20,150,0,-1)])
        self.assertEqual(target.to_dict(),before)

if __name__=='__main__':unittest.main()
