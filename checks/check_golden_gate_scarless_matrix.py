"""Independent concatenation/rotation oracle across Golden Gate geometries."""
import sys,json,random,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from cloning.golden_gate_scarless import plan_scarless,prepared_document,link_history
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.primer_duplex import primer_duplex

def dna(seed,n):return ''.join(random.Random(seed).choices('ACGT',k=n))

successful=0;rejected={};enzymes={};started=time.monotonic()
for enzyme in GOLDEN_GATE_ENZYMES:
    enzymes[enzyme]=0
    for count in (1,2,5):
        for circular in (False,True):
            for seed in range(3):
                sources=[Sequence(name=f'Generated {i+1}',seq=dna(10000+seed*100+i,100+11*i),topology='linear',features=[Feature(name='Retained coding DNA',start=10,end=70,type='CDS')]) for i in range(count)]
                try:plan=plan_scarless(sources,enzyme,circular=circular,origin=17 if circular else 0)
                except ValueError as error:
                    key=str(error);rejected[key]=rejected.get(key,0)+1;continue
                expected=''.join(source.seq for source in sources)
                if circular:expected=expected[17:]+expected[:17]
                assert plan.product.seq==expected and len(plan.product.features)==count
                for source,feature in zip(sources,plan.product.features):
                    assert ''.join(plan.product.seq[a:b] for a,b in (feature.parts or [(feature.start,feature.end)]))==source.seq[10:70]
                for primer in plan.product_primers:assert not any(base.state!='match' for base in primer_duplex(plan.product,primer) if base.position is not None)
                for i in range(count):
                    pcr=prepared_document(plan,i);digest=prepared_document(plan,i,digested=True);f,r=plan.primers[2*i:2*i+2]
                    assert pcr.seq.startswith(f.sequence) and pcr.seq.endswith(reverse_complement(r.sequence))
                    assert len(digest.features)==1 and len(pcr.features)==1
                restored=Sequence.from_dict(plan.product.to_dict());assert restored.to_dict()==plan.product.to_dict()
                successful+=1;enzymes[enzyme]+=1
assert all(value>=2 for value in enzymes.values())
# Benchmark generated workload; this is model time, not a wet-lab performance estimate.
def generated_site_free(seed,n,enzyme):
    text=dna(seed,n);pattern=GOLDEN_GATE_ENZYMES[enzyme]['pattern']
    # Synthetic benchmark generation only: no real sequence is domesticated.
    for _ in range(1000):
        found=next((text.find(site) for site in (pattern,reverse_complement(pattern)) if site in text),None)
        if found is None:return text
        text=text[:found]+('A' if text[found]!='A' else 'C')+text[found+1:]
    raise AssertionError('Could not generate a site-free benchmark fixture')
large_sources=[Sequence(name=f'Large part {i}',seq=generated_site_free(2200+i,25000,'PaqCI'),topology='linear') for i in range(6)]
large=None
for enzyme in ('PaqCI','AarI','SapI','BsaI'):
    stamp=time.monotonic()
    try:large=plan_scarless(large_sources,enzyme)
    except ValueError:continue
    large_ms=round((time.monotonic()-stamp)*1000,2);break
assert large is not None and large.product.seq==''.join(s.seq for s in large_sources)
report=dict(passed=True,cases=successful,rejected_cases=sum(rejected.values()),rejection_reasons=rejected,enzyme_cases=enzymes,enzyme_count=len(enzymes),large_bases=len(large.product),large_plan_ms=large_ms,seconds=round(time.monotonic()-started,3),limits='Generated sequence/annotation/PCR/cut/ligation checks. Expected unsupported sequence cases are recorded as explicit rejections; no wet-lab yield or empirical fidelity claim.')
Path('validation/preview-65-simulation-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in report.items() if k not in ('enzyme_cases','rejection_reasons')}))
