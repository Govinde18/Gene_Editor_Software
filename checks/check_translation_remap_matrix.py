"""Generated-DNA programmed-codon consistency across homology preparation choices."""
import sys,json,random,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from core.features import Feature
from core.cloning_regions import region_dna,region_mapping
from core.cloning_annotations import transfer_segments
from core.cloning_translation import ordered_codon_location
from core.primers import reverse_complement
from smart_tools.translation_exceptions import translated_codons
from cloning.homology import plan_homology
plans=proteins=codons=0
for seed in range(2):
    rng=random.Random(42100+seed)
    for kind,base_parts in [('simple',[[20,50]]),('origin',[[115,120],[0,4]]),('spliced',[[20,24],[50,55]]),('slippage',[[20,33],[32,49]])]:
        for strand in (1,-1):
            parts=base_parts if strand==1 else base_parts[::-1];positions=[p for a,b in parts for p in (range(a,b) if strand==1 else range(b-1,a-1,-1))]
            text=[rng.choice('ACGT') for _ in range(120)]
            for indices,payload in ((positions[:3],'ATG'),(positions[3:6],'TGA'),(positions[-3:],'TAA')):
                for p,base in zip(indices,payload if strand==1 else payload.translate(str.maketrans('ACGT','TGCA'))):text[p]=base
            q={'transl_except':f'(pos:{ordered_codon_location(positions[3:6],strand,120,kind=="origin")},aa:Sec)'}
            if kind=='slippage':q['ribosomal_slippage']=''
            f=Feature(name=f'{kind} {strand}',type='CDS',start=min(a for a,b in parts),end=max(b for a,b in parts),strand=strand,parts=parts,qualifiers=q)
            source=Sequence(name='Generated donor',seq=''.join(text),topology='circular' if kind=='origin' else 'linear',features=[f])
            for reverse in (False,True):
                if kind=='origin':dna=region_dna(source.seq,81,40,True,reverse);segments=region_mapping(120,81,40,True,reverse)
                else:dna=reverse_complement(source.seq) if reverse else source.seq;segments=[(0,120,0,-1 if reverse else 1)]
                prepared=Sequence(name=source.name,seq=dna,topology='linear');counts=transfer_segments(source,prepared,segments);assert counts['translation_review']==0
                for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
                    for preparation in ('Opened vector','PCR amplify vector'):
                        for start,end in ((0,0),(100,140)):
                            vector=Sequence(name='Generated vector',seq=''.join(rng.choice('ACGT') for _ in range(400)));before=[copy.deepcopy(s.to_dict()) for s in (source,prepared,vector)]
                            plan=plan_homology(vector,[(prepared.name,prepared.seq)],start,end,method=method,preparation=preparation);product=plan.product;issues=[]
                            counts=transfer_segments(prepared,product,[(0,len(prepared),start,1)],issues=issues);assert counts['translation_review']==0 and counts['features']==1
                            mapped=next(q for q in product.features if q.name==f.name);old=translated_codons(source,f);new=translated_codons(product,mapped)
                            assert [aa for aa,pos in old]==[aa for aa,pos in new]
                            assert any(aa=='U' for aa,pos in new)
                            if reverse or kind=='origin' or start:assert mapped.qualifiers.get('gge_coding_remap')
                            old_dna=''.join(source.seq[p] for aa,pos in old for p in pos);new_dna=''.join(product.seq[p] for aa,pos in new for p in pos)
                            if f.strand<0:old_dna=old_dna.translate(str.maketrans('ACGT','TGCA'))
                            if mapped.strand<0:new_dna=new_dna.translate(str.maketrans('ACGT','TGCA'))
                            assert old_dna==new_dna and product.seq==vector.seq[:start]+prepared.seq+vector.seq[end:]
                            assert [s.to_dict() for s in (source,prepared,vector)]==before
                            proteins+=1;codons+=len(new);plans+=1
report=dict(passed=True,plans=plans,protein_comparisons=proteins,codon_comparisons=codons,limits='Generated DNA; simple, circular-origin, joined exon and overlapping slippage features on both strands, both orientations, three homology methods, two vector preparations and insertion/replacement. Checks DNA, position order, computed protein and unchanged inputs; not experimental validation or reaction yield.')
Path('validation/preview-42-translation-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
