"""Exact local codon qualifiers survive verified cloning geometry, or remain for review."""
import copy,unittest
from unittest.mock import patch
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.cloning_annotations import transfer_segments
from core.cloning_regions import region_dna,region_mapping
from core.cloning_translation import remap_coding_qualifiers,ordered_codon_location,GENERATED_REVIEW
from smart_tools.translation_exceptions import exact_codon_positions,exception_map,translated_codons

def fixture(strand=1):
    payload='ATGTGAGCCTAA';text='CCCCC'+(payload if strand==1 else reverse_complement(payload))+'C'*13
    location='9..11' if strand==1 else 'complement(12..14)'
    return Sequence(seq=text,topology='linear',features=[Feature(name='Sec',type='CDS',start=5,end=17,strand=strand,qualifiers={'transl_except':f'(pos:{location},aa:Sec)'})])

class CloningTranslationTests(unittest.TestCase):
    def test_exact_positions_reject_large_endpoints_before_iteration_or_len(self):
        class Oversized:
            parts=[];strand=1
            def __len__(self):raise AssertionError('Endpoint validation must precede len')
            def __iter__(self):raise AssertionError('An invalid range must not expand')
        from Bio.SeqFeature import SimpleLocation
        location=Oversized();location.parts=[SimpleLocation(0,10**100,strand=1)]
        with patch('smart_tools.translation_exceptions.Location.fromstring',return_value=location):
            with self.assertRaisesRegex(ValueError,'outside'):exact_codon_positions('ignored',30,1)
        for text in ('1..1000000000','1..'+'9'*100,'29..31'):
            with self.assertRaises(ValueError):exact_codon_positions(text,30,1)

    def test_location_lengths_are_checked_before_position_expansion(self):
        from Bio.SeqFeature import SimpleLocation
        class Long:
            parts=[SimpleLocation(0,30,strand=1)];strand=1
            def __len__(self):return 30
            def __iter__(self):raise AssertionError('A long local interval must not expand')
        with patch('smart_tools.translation_exceptions.Location.fromstring',return_value=Long()):
            with self.assertRaisesRegex(ValueError,'one codon'):exact_codon_positions('ignored',30,1)

    def test_remote_fuzzy_mixed_strand_and_partial_exceptions_require_review(self):
        for text in ('<1..3','J00194:1..3','join(1,complement(2),3)','1..2'):
            with self.subTest(text=text),self.assertRaises(ValueError):exact_codon_positions(text,30,1)
        self.assertEqual(exact_codon_positions('join(29..30,1)',30,1,True),(28,29,0))
        self.assertEqual(exact_codon_positions('complement(join(29..30,1))',30,-1,True),(0,29,28))

    def test_all_strands_reversals_shifts_and_target_topologies_preserve_translation(self):
        for strand in (-1,1):
            for direction in (-1,1):
                for offset in (0,7,20):
                    for circular in (False,True):
                        source=fixture(strand);before=copy.deepcopy(source.to_dict());text=source.seq if direction==1 else reverse_complement(source.seq)
                        target=Sequence(seq='G'*offset+text+'G'*9,topology='circular' if circular else 'linear');issues=[]
                        counts=transfer_segments(source,target,[(0,len(source),offset,direction)],issues=issues);mapped=target.features[0]
                        self.assertEqual(counts['translation_review'],0);self.assertEqual(''.join(aa for aa,pos in translated_codons(target,mapped)),'MUA*')
                        if offset or direction<0:self.assertIn('gge_coding_remap',mapped.qualifiers)
                        self.assertEqual(source.to_dict(),before)

    def test_multiple_list_exceptions_preserve_names_and_scalar_shape(self):
        s=fixture();s.features[0].qualifiers['transl_except']=['(pos:9..11,aa:Sec)','(pos:12..14,aa:Pyl)'];t=Sequence(seq='GGG'+s.seq,topology='linear')
        transfer_segments(s,t,[(0,len(s),3,1)]);f=t.features[0]
        self.assertEqual(f.qualifiers['transl_except'],['(pos:12..14,aa:Sec)','(pos:15..17,aa:Pyl)']);self.assertEqual(''.join(aa for aa,pos in translated_codons(t,f)),'MUO*')

    def test_joined_origin_spliced_and_overlapping_slippage_codons(self):
        for kind,parts in [('origin',[[55,60],[0,4]]),('spliced',[[4,8],[30,35]]),('slippage',[[4,17],[16,33]])]:
            for strand in (-1,1):
                ordered=parts if strand==1 else parts[::-1];positions=[p for a,b in ordered for p in (range(a,b) if strand==1 else range(b-1,a-1,-1))]
                text=list('C'*60);codon=positions[3:6]
                for p,base in zip(codon,'TGA' if strand==1 else 'ACT'):text[p]=base
                q={'transl_except':f'(pos:{ordered_codon_location(codon,strand,60,kind=="origin")},aa:Sec)'}
                if kind=='slippage':q['ribosomal_slippage']=''
                f=Feature(name=kind,type='CDS',start=min(a for a,b in parts),end=max(b for a,b in parts),strand=strand,parts=ordered,qualifiers=q)
                source=Sequence(seq=''.join(text),topology='circular' if kind=='origin' else 'linear',features=[f])
                for reverse in (False,True):
                    if kind=='origin':dna=region_dna(source.seq,51,10,True,reverse);segments=region_mapping(60,51,10,True,reverse)
                    else:dna=reverse_complement(source.seq) if reverse else source.seq;segments=[(0,60,0,-1 if reverse else 1)]
                    target=Sequence(seq=dna,topology='linear');counts=transfer_segments(source,target,segments)
                    self.assertEqual(counts['translation_review'],0);self.assertEqual([aa for aa,pos in translated_codons(target,target.features[0])],[aa for aa,pos in translated_codons(source,f)])

    def test_slippage_without_coordinate_exceptions_keeps_explicit_segment_order(self):
        s=Sequence(seq='ACGT'*20,features=[Feature(type='CDS',start=10,end=40,parts=[[10,25],[24,40]],qualifiers={'ribosomal_slippage':''})]);t=Sequence(seq=reverse_complement(s.seq),topology='linear')
        counts=transfer_segments(s,t,[(0,len(s),0,-1)]);self.assertEqual(counts['translation_review'],0)
        self.assertEqual([aa for aa,pos in translated_codons(s,s.features[0])],[aa for aa,pos in translated_codons(t,t.features[0])])

    def test_existing_review_and_unsupported_qualifiers_are_retained_unchanged(self):
        for q in ({'gge_translation_review':'User review required'},{'anticodon':'(pos:9..11,aa:Sec)'},{'rpt_unit_range':'9..11'},{'tag_peptide':'9..11'}):
            s=fixture();s.features[0].qualifiers.update(q);t=Sequence(seq='GGG'+s.seq,topology='linear');counts=transfer_segments(s,t,[(0,len(s),3,1)])
            self.assertEqual(counts['translation_review'],1);self.assertEqual(t.features[0].qualifiers['transl_except'],s.features[0].qualifiers['transl_except'])
            if 'gge_translation_review' in q:self.assertEqual(t.features[0].qualifiers['gge_translation_review'],q['gge_translation_review'])

    def test_invalid_exception_keeps_dna_plan_with_review_reason(self):
        for value in ('(pos:<9..11,aa:Sec)','(pos:17,aa:TERM)','(pos:J00194:9..11,aa:Sec)','(pos:1..1000000000,aa:Sec)','(pos:10..12,aa:Sec)'):
            s=fixture();s.features[0].qualifiers['transl_except']=value;t=Sequence(seq='GGG'+s.seq,topology='linear');issues=[];counts=transfer_segments(s,t,[(0,len(s),3,1)],issues=issues)
            self.assertEqual(counts['features'],1);self.assertEqual(counts['translation_review'],1);self.assertEqual(t.features[0].qualifiers['transl_except'],value)
            self.assertTrue(any('require review' in text for text in issues))

    def test_missing_ambiguous_mapping_and_synonymous_change_cannot_clear_review(self):
        for mode in ('missing','ambiguous','synonymous'):
            s=fixture();t=Sequence(seq='G'*7+s.seq+'GGG',topology='linear');segments=[(0,len(s),7,1)];transfer_segments(s,t,segments);f=t.features[0].copy();f.qualifiers['gge_translation_review']=GENERATED_REVIEW;before=copy.deepcopy(f.to_dict())
            if mode=='missing':segments=[(0,8,7,1)]
            elif mode=='ambiguous':segments+=segments
            else:t.seq=t.seq[:20]+'T'+t.seq[21:]
            with self.assertRaises(ValueError):remap_coding_qualifiers(s,t,s.features[0],f,segments)
            self.assertEqual(f.to_dict(),before)

    def test_provenance_is_bounded_and_existing_notes_are_not_rewritten(self):
        s=fixture();s.features[0].notes='Original note at positions 9..11';s.features[0].qualifiers['gge_coding_remap']=['old']*20;t=Sequence(seq='GGG'+s.seq,topology='linear')
        transfer_segments(s,t,[(0,len(s),3,1)]);f=t.features[0]
        self.assertEqual(len(f.qualifiers['gge_coding_remap']),8);self.assertTrue(all(len(x)<=5000 for x in f.qualifiers['gge_coding_remap']));self.assertEqual(f.notes,s.features[0].notes)
    def test_repeated_large_coding_parts_are_bounded_before_translation(self):
        s=fixture();f=s.features[0];f.parts=[[5,17]]*21_000;f.qualifiers['ribosomal_slippage']='';mapped=f.copy()
        with patch('core.cloning_translation.translated_codons',side_effect=AssertionError('Size must be checked first')):
            with self.assertRaisesRegex(ValueError,'250,000'):remap_coding_qualifiers(s,s,f,mapped,[(0,len(s),0,1)])
    def test_codon_start_and_incomplete_ends_are_verified_in_their_original_order(self):
        for offset in (1,2):
            s=fixture();f=s.features[0];f.qualifiers['codon_start']=str(offset+1);positions=tuple(range(5+offset+3,5+offset+6));f.qualifiers['transl_except']=f'(pos:{ordered_codon_location(positions,1,len(s))},aa:Sec)'
            t=Sequence(seq='GGG'+reverse_complement(s.seq),topology='linear');counts=transfer_segments(s,t,[(0,len(s),3,-1)])
            self.assertEqual(counts['translation_review'],0);self.assertEqual([aa for aa,pos in translated_codons(s,f)],[aa for aa,pos in translated_codons(t,t.features[0])])
            bad=t.features[0].copy();bad.qualifiers['gge_translation_review']=GENERATED_REVIEW
            # Mutate a prefix base outside complete translated codons: full coding DNA still matters.
            t.seq=t.seq[:27]+'A'+t.seq[28:]
            with self.assertRaisesRegex(ValueError,'Coding DNA'):remap_coding_qualifiers(s,t,f,bad,[(0,len(s),3,-1)])
    def test_invalid_mapping_direction_is_not_interpreted_as_reverse(self):
        s=fixture();t=Sequence(seq=reverse_complement(s.seq),topology='linear');transfer_segments(s,t,[(0,len(s),0,-1)])
        with self.assertRaisesRegex(ValueError,'Invalid retained'):remap_coding_qualifiers(s,t,s.features[0],t.features[0],[(0,len(s),0,0)])
    def test_native_dna_and_genbank_reopen_keep_remapped_exception_and_provenance(self):
        import tempfile
        from pathlib import Path
        from core.engine import CoreEngine
        s=fixture(-1);t=Sequence(seq='GGG'+reverse_complement(s.seq),topology='linear');transfer_segments(s,t,[(0,len(s),3,-1)])
        with tempfile.TemporaryDirectory() as folder:
            for suffix in ('.gge','.dna','.gb'):
                path=str(Path(folder)/('remapped'+suffix));writer=CoreEngine();writer.set_sequence(t.clone());writer.save(path);reader=CoreEngine();reader.load_file(path);f=reader.sequence.features[0]
                self.assertEqual(''.join(aa for aa,pos in translated_codons(reader.sequence,f)),'MUA*');self.assertIn('gge_coding_remap',f.qualifiers)
