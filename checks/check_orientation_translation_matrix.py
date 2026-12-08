"""Generated-DNA orientation checks across every origin, with annotations and primers."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tests.test_orientation_translation import fixture,coding
from core.sequence_orientation import orient_sequence
from core.primers import reverse_complement
from smart_tools.translation_exceptions import translated_codons
transforms=proteins=primer_sites=0
for seed in (4301,4302,4303):
    for kind in ('simple','origin','spliced','repeat'):
        for strand in (1,-1):
            source=fixture(kind,strand,seed);source.history_colors=[dict(start=20,end=35,strand=0,color='#2589ab')]
            source.chemistry=dict(left_type='5prime',right_type='3prime',left_overhang='AGTC',right_overhang='GTCA',left_phosphate='present',right_phosphate='absent')
            before=copy.deepcopy(source.to_dict());old_protein=[aa for aa,pos in translated_codons(source,source.features[0])]
            for operation,origin in [('reverse_complement',0)]+[('rotate_origin',o) for o in range(80)]:
                result=orient_sequence(source,operation,origin);feature=result.features[0]
                assert result.seq==(reverse_complement(source.seq) if operation=='reverse_complement' else source.seq[origin:]+source.seq[:origin])
                assert coding(source,source.features[0])==coding(result,feature) and [aa for aa,pos in translated_codons(result,feature)]==old_protein
                for old,new in zip(source.primers,result.primers):
                    assert old.sequence==new.sequence
                    if old.is_bound:
                        a=(source.seq*2)[old.start:old.end];b=(result.seq*2)[new.start:new.end]
                        if old.strand<0:a=reverse_complement(a)
                        if new.strand<0:b=reverse_complement(b)
                        assert a==b;primer_sites+=1
                for field in ('type','overhang','phosphate'):
                    for end in ('left','right'):
                        original=('right' if end=='left' else 'left') if operation=='reverse_complement' else end
                        assert result.chemistry[end+'_'+field]==source.chemistry[original+'_'+field]
                for key in ('dna_colors','history_colors'):
                    expected={79-p if operation=='reverse_complement' else (p-origin)%80 for region in getattr(source,key) for p in range(region['start'],region['end'])}
                    observed={p for region in getattr(result,key) for p in range(region['start'],region['end'])};assert observed==expected
                assert source.to_dict()==before
                transforms+=1;proteins+=1
report=dict(passed=True,transforms=transforms,protein_comparisons=proteins,primer_site_comparisons=primer_sites,limits='Three generated DNAs per feature kind, both strands, all 80 origins and reversal. Checks coding DNA/protein, declared end-field swaps, color intervals, primer binding DNA/ordered oligos and unchanged inputs. Declared chemistry is metadata, not experimental end-chemistry validation.')
Path('validation/preview-43-orientation-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
