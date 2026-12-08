"""Prepared-template site evidence across random DNA, both strands and tail lengths."""
import sys,json,random,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cloning.gibson import GibsonPrimer
from core.primers import reverse_complement
from core.designed_binding_review import review_designed_binding
rng=random.Random(49049);cases=sites=0
for case in range(40):
    dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
    motif=dna(20);template=motif+dna(30)+motif
    for strand in (1,-1):
        anneal=motif if strand>0 else reverse_complement(motif)
        for tail_length in (0,6,25):
            tail=dna(tail_length);primer=GibsonPrimer('Generated planned primer',tail+anneal,tail,anneal);before=copy.deepcopy(vars(primer));review=review_designed_binding(primer,'Prepared template',template,strand);binding=review.binding
            assert binding.matching_sites>=2 and review.planned_tail==tail and review.planned_annealing==anneal and vars(primer)==before
            primary=binding.sites[binding.selected_index];assert primary.coordinates==((0,20,1) if strand>0 else (len(template)-20,len(template),-1))
            for site in binding.sites:
                assert site.calculated and site.kind=='3prime' and not site.mismatch_positions and site.end<=len(template)
                assert site.annealed.endswith(anneal) and site.prefix+site.annealed==primer.sequence
                reference=template[site.start:site.end];assert site.reference==reference and site.oriented==(reverse_complement(reference) if site.strand<0 else reference) and site.annealed==site.oriented
                sites+=1
            cases+=1
report=dict(passed=True,designed_primers=cases,site_comparisons=sites,limits='Forty generated templates, both strands and 0/6/25-base tails. Real model primer Tm estimates are captured without changing the design; this matrix checks matching/orientation/partition evidence, not thermodynamic equivalence or experimental specificity. All planned annealing bases are required; prepared templates remain linear.')
Path('validation/preview-49-designed-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
