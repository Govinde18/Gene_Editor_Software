"""Independent literal ligation oracles for mixed Type IIS preparations."""
from pathlib import Path
import sys,importlib.util,json,random,copy
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cloning import golden_gate_mixed as m
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.experiment_history import unpack_snapshot,validate_history
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from tests.test_golden_gate_direct_vector import fixture
def dna(seed,n):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
def flanked(payload,left,right,enzyme):
    info=GOLDEN_GATE_ENZYMES[enzyme];prefix='GCGC'+info['pattern']+'A'*info['cut_offset'];suffix='T'*info['cut_offset']+reverse_complement(info['pattern'])+'GCGC'
    return Sequence(name='Prepared donor',seq=prefix+left+payload+right+suffix,topology='linear',features=[Feature(name='Donor body',start=len(prefix)+len(left),end=len(prefix)+len(left)+len(payload))])
cases=0;rejections=0
for enzyme,info in GOLDEN_GATE_ENZYMES.items():
    vector,donor,backbone,expected=fixture(enzyme);width=info['overhang'];left,right=('GCTT','AATG') if width==4 else ('GCT','AAT')
    for preparation in ('pcr','digest'):
        source=donor if preparation=='pcr' else flanked(donor.seq,left,right,enzyme)
        parts=[m.MixedComponent(vector,'digest',True),m.MixedComponent(source,preparation)];before=[copy.deepcopy(c.source.to_dict()) for c in parts]
        for origin in (0,10,len(backbone)-2):
            plan=m.plan_mixed(parts,enzyme,origin=origin);raw=backbone+donor.seq
            assert plan.product.seq==raw[origin:]+raw[:origin]
            assert len(plan.primers)==(2 if preparation=='pcr' else 0) and not plan.primer_pairs[0]
            for i,c in enumerate(parts):
                prepared=m.prepared_document(plan,i);digested=m.prepared_document(plan,i,digested=True)
                assert prepared.seq==(plan.prepared[i][1] if preparation=='pcr' and i else c.source.seq)
                assert digested.seq==plan.digested[i].insert
            m.link_history(plan,plan.product);validate_history(plan.product._saved_provenance)
            assert sum(n['kind']=='pcr' for n in plan.product._saved_provenance['nodes'])==(1 if preparation=='pcr' else 0)
            assert [c.source.to_dict() for c in parts]==before
            cases+=1
    middle='CGAG' if width==4 else 'CGA';second=dna(900,90)
    source=flanked(donor.seq,left,middle,enzyme)
    try:plan=m.plan_mixed([m.MixedComponent(vector,'digest',True),m.MixedComponent(source,'digest'),m.MixedComponent(Sequence(name='PCR donor',seq=second,topology='linear'),'pcr')],enzyme)
    except ValueError as e:
        if 'internal' in str(e) or 'additional' in str(e) or 'found' in str(e):rejections+=1;continue
        raise
    assert plan.product.seq==backbone+donor.seq+middle+second
    assert [len(pair) for pair in plan.primer_pairs]==[0,0,2]
    assert plan.contexts==[('PCR donor',second,1),('PCR donor',second,-1)]
    assert plan.product.chemistry['dam']=='unknown'
    assert any(f.name=='Donor body' and plan.product.seq[f.start:f.end]==donor.seq for f in plan.product.features)
    cases+=1
report=dict(passed=True,cases=cases,explicit_sequence_rejections=rejections,enzymes=len(GOLDEN_GATE_ENZYMES),scope='Exact direct-vector/PCR-donor, all-direct and mixed three-component end ligation with product rotation, annotation, prepared molecules, history and source-preservation oracles.')

import time
def site_free(seed,n):
    seq=dna(seed,n)
    for _ in range(100):
        if 'GGTCTC' not in seq and 'GAGACC' not in seq:return 'ACGT'+seq[4:-4]+'ACGT'
        seq=seq.replace('GGTCTC','GGTCTA').replace('GAGACC','GAGACA')
    raise AssertionError('Could not make a site-free synthetic benchmark')
vbody=site_free(9901,149000);dbody=site_free(9902,100);pbody=site_free(9903,900)
vector=flanked(vbody,'AATG','GCTT','BsaI');vector.topology='circular'
direct=flanked(dbody,'GCTT','CGAG','BsaI');pcr=Sequence(name='Synthetic large PCR donor',seq=pbody,topology='linear')
stamp=time.perf_counter();plan=m.plan_mixed([m.MixedComponent(vector,'digest',True),m.MixedComponent(direct,'digest'),m.MixedComponent(pcr,'pcr')]);elapsed=round((time.perf_counter()-stamp)*1000,3)
assert plan.product.seq=='AATG'+vbody+'GCTT'+dbody+'CGAG'+pbody
report.update(large_product_bases=len(plan.product),large_plan_ms=elapsed,benchmark='Generated site-free DNA; exact end and annotation model, not experimental yield or a UI-render benchmark')

Path('validation/preview-68-simulation-matrix.json').write_text(json.dumps(report,indent=2));print(report)
