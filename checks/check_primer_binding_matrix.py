"""Generated binding-review coordinate, orientation and mismatch consistency."""
import sys,json,random,copy,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from core.primer_binding_review import binding_review
rng=random.Random(4516);cases=sites=0;started=time.perf_counter()
for case in range(40):
    dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
    motif=dna(20);text=dna(30)+motif+dna(30)+reverse_complement(motif)+dna(30)+motif+dna(30)
    for reverse in (False,True):
        source_text=reverse_complement(text) if reverse else text
        for circular in (False,True):
            # Rotate circular input inside an exact site to exercise origin review.
            ref=source_text[40:]+source_text[:40] if circular else source_text
            for kind in ('exact','prefix','mismatch','five'):
                oligo=motif
                if kind=='prefix':oligo='TTGG'+motif
                if kind=='mismatch':oligo=motif[:10]+next(c for c in 'ACGT' if c!=motif[10])+motif[11:]
                if kind=='five':oligo=motif+'TTGG'
                primer=Primer(name='Generated site evidence',sequence=oligo)
                s=Sequence(seq=ref,topology='circular' if circular else 'linear',primers=[primer],hybridization={'enabled':True,'min_match':16 if kind=='mismatch' else 20,'min_tm':0.0,'allow_mismatch':kind=='mismatch','show_5prime':kind=='five','min_5prime':20})
                before=copy.deepcopy(s.to_dict());review=binding_review(s,primer)
                assert review.matching_sites>=3,(case,reverse,circular,kind)
                for index,site in enumerate(review.sites):
                    assert site.calculated and 0<=site.start<len(s) and site.start<site.end<=site.start+len(s)
                    top=ref[site.start:min(site.end,len(s))]+(ref[:site.end-len(s)] if site.end>len(s) else '')
                    assert site.reference==top
                    assert site.oriented==(reverse_complement(top) if site.strand==-1 else top)
                    assert len(site.annealed)==len(site.oriented)
                    assert site.prefix+site.annealed+site.suffix==oligo
                    observed=tuple(len(site.prefix)+i+1 for i,(a,b) in enumerate(zip(site.annealed,site.oriented)) if a!=b)
                    assert site.mismatch_positions==observed and len(observed)<=int(kind=='mismatch')
                    clicked=binding_review(s,primer,site.coordinates)
                    assert clicked.sites[clicked.selected_index].coordinates==site.coordinates
                    sites+=1
                assert s.to_dict()==before
                cases+=1
report=dict(passed=True,cases=cases,site_comparisons=sites,seconds=round(time.perf_counter()-started,3),limits='Generated DNA only: both strands, linear and rotated circular references, exact oligos, unmatched prefixes, one internal mismatch and 5-prime-only matches. Verifies reference/oriented strings, oligo segmentation, mismatch numbering, clicked-site identity and unchanged source metadata. Does not establish experimental specificity, thermodynamic equivalence or reaction success.')
Path('validation/preview-45-primer-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
