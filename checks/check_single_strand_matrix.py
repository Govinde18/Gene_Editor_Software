"""Exact DNA, coding annotation, primer and direct-vector orientation oracles."""
import sys,json,random,time,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.primer_duplex import primer_duplex
from cloning.gibson_simulation import prepared_document,link_gibson_history,GibsonComponent,simulate_gibson,prepared_document
from cloning.golden_gate_scarless import plan_scarless
from cloning.golden_gate_vector_digest import digest_vector
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from tests.test_golden_gate_direct_vector import fixture

def dna(seed,n):return ''.join(random.Random(seed).choices('ACGT',k=n))
def coding(model,feature):return ''.join(reverse_complement(model.seq[a:b]) if feature.strand<0 else model.seq[a:b] for a,b in feature.parts or [(feature.start,feature.end)])

started=time.monotonic();homology_cases=0;vector_cases=0
for method in ('Gibson Assembly','In-Fusion','NEBuilder HiFi'):
    for count in (2,4):
        for circular in (False,True):
            for split in (False,True):
                for added in (False,True):
                    for orientation in (1,-1):
                        for seed in range(3):
                            components=[];expected_coding=[]
                            for i in range(count):
                                raw=dna(seed*100+i,100)
                                feature=Feature(name=f'Marker {i}',type='CDS',start=10 if orientation==1 else 30,end=70 if orientation==1 else 90,strand=orientation)
                                source=Sequence(name=f'Component {i}',seq=raw if orientation==1 else reverse_complement(raw),topology='linear',features=[feature])
                                expected_coding.append(raw[10:70]);components.append(GibsonComponent(source,added_prefix=' ct ' if added else '',added_suffix='gg' if added else ''))
                            before=[copy.deepcopy(c.source.to_dict()) for c in components]
                            for origin in ((0,31) if circular else (0,)):
                                plan=simulate_gibson(components,method_name=method,overlap=15 if method=='In-Fusion' else 20,overlap_tm=None if method=='In-Fusion' else 48,circular=circular,split=split,origin=origin)
                                natural=''.join(('CT' if added else '')+c.source.seq+('GG' if added else '') for c in components)
                                expected=natural[origin:]+natural[:origin] if circular else natural
                                assert plan.product.seq==expected and plan.method_name==method
                                assert [coding(plan.product,f) for f in plan.product.features]==expected_coding
                                for index,step in enumerate(plan.preparation_steps):
                                    f,r=step['primers'];assert step['sequence']==f.overlap_region+components[index].source.seq+reverse_complement(r.overlap_region)
                                    assert prepared_document(plan,index).chemistry['dam']=='no'
                                assert [c.source.to_dict() for c in components]==before
                                homology_cases+=1

for enzyme in GOLDEN_GATE_ENZYMES:
    source,insert,backbone,original_product=fixture(enzyme);n=len(source);w=GOLDEN_GATE_ENZYMES[enzyme]['overhang']
    for rotation in (0,2,100,n-3):
        rotated=Sequence(name=source.name,seq=source.seq[rotation:]+source.seq[:rotation],topology='circular')
        digest=digest_vector(rotated,enzyme);assert digest.backbone.seq==backbone
        plan=plan_scarless([digest.backbone,insert],enzyme,direct_vector=digest,origin=digest.original_origin)
        if rotation<100+w:
            expected=original_product[rotation:]+original_product[:rotation]
        elif rotation>=n-w-100:
            start=100+w+len(insert)+rotation-(n-w-100);expected=original_product[start:]+original_product[:start]
        else:expected=backbone+insert.seq
        assert plan.product.seq==expected and len(plan.primers)==2 and not plan.primer_pairs[0]
        for primer in plan.product_primers:assert not any(b.state=='mismatch' for b in primer_duplex(plan.product,primer))
        vector_cases+=1

large=[GibsonComponent(Sequence(name=f'Large {i}',seq=dna(2300+i,25000),topology='linear'),added_prefix='CT',added_suffix='GG') for i in range(6)]
stamp=time.monotonic();plan=simulate_gibson(large,method_name='NEBuilder HiFi',overlap_tm=48);large_ms=round((time.monotonic()-stamp)*1000,2)
assert plan.product.seq==''.join('CT'+c.source.seq+'GG' for c in large)
report=dict(passed=True,homology_cases=homology_cases,direct_vector_cases=vector_cases,enzyme_geometries=len(GOLDEN_GATE_ENZYMES),large_bases=len(plan.product),large_plan_ms=large_ms,seconds=round(time.monotonic()-started,3),scope='Generated exact DNA/coding annotation/primer preparation and direct-vector origin cases; no experimental reaction success or proprietary Tm equivalence claim.')

from core.experiment_history import unpack_snapshot
from core.primers import reverse_complement
ss_cases=0;ss_rejections=0
for seed in range(20):
    vector=Sequence(name='Prepared vector',seq=dna(4000+seed,400),topology='linear',features=[Feature(name='Backbone marker',start=40,end=100)])
    payload=dna(4100+seed,17)
    for left,right in ((15,15),(20,25),(35,40)):
        oriented=vector.seq[-left:]+payload+vector.seq[:right]
        for strand in (1,-1):
            ordered=oriented if strand==1 else reverse_complement(oriented)
            source=Sequence(name='Oligo',seq=oriented,topology='linear',features=[Feature(name='Payload',start=left,end=left+len(payload))])
            before=source.to_dict()
            parts=[GibsonComponent(vector,pcr=False,vector=True),GibsonComponent(source,pcr=False,strandedness='single',ordered_sequence=ordered,strand=strand)]
            for origin in (0,395,407):
                plan=simulate_gibson(parts,method_name='NEBuilder HiFi',overlap=15,origin=origin)
                expected=vector.seq+payload;expected=expected[origin:]+expected[:origin]
                assert plan.product.seq==expected and not plan.primers
                assert [len(j[2]) for j in plan.junctions]==[left,right]
                assert plan.preparation_steps[1]['sequence']==ordered
                assert ''.join(plan.product.seq[r['start']:r['end']] for r in plan.product.history_colors)==payload
                prepared=prepared_document(plan,1);assert prepared.seq==ordered and prepared.file_metadata['strandedness']=='single'
                marker=prepared.features[0];assert prepared.seq[marker.start:marker.end]==(payload if strand==1 else reverse_complement(payload))
                link_gibson_history(plan,plan.product)
                assert any(unpack_snapshot(n['snapshot']).seq==ordered and unpack_snapshot(n['snapshot']).file_metadata.get('strandedness')=='single' for n in plan.product._saved_provenance['nodes'])
                assert source.to_dict()==before
                ss_cases+=1
from dataclasses import replace
v=parts[0];ss=parts[1]
invalid=[([v,ss],dict(method_name='Gibson Assembly')),([v,ss],dict(method_name='In-Fusion')),([v,ss],dict(circular=False)),([replace(v,pcr=True),ss],{}),([v,replace(ss,pcr=True)],{}),([replace(v,vector=False),ss],{}),([v,ss,ss],{}),([replace(v,source=Sequence(seq=v.source.seq,topology='circular')),ss],{})]
for changed in (replace(ss,strand=0),replace(ss,strand=True),replace(ss,ordered_sequence='A'*len(ss.source)),replace(ss,added_prefix='CT'),replace(ss,source=Sequence(seq='N'*60,topology='linear')),replace(ss,source=Sequence(seq='A'*201,topology='linear'),ordered_sequence='A'*201),replace(ss,source=Sequence(seq=dna(7200,70),topology='linear'),ordered_sequence=''),replace(ss,source=Sequence(seq=v.source.seq[-15:]+v.source.seq[:15],topology='linear'),ordered_sequence='',strand=1)):
    invalid.append(([v,changed],{}))
for parts,options in invalid:
    try:simulate_gibson(parts,overlap=15,**dict(dict(method_name='NEBuilder HiFi'),**options))
    except ValueError:ss_rejections+=1
    else:raise AssertionError('Invalid oligo request was accepted')
assert ss_rejections==16
vector=Sequence(name='Large prepared vector',seq=dna(8000,150000),topology='linear');payload=dna(8001,17)
oligo=Sequence(name='Large-vector oligo',seq=vector.seq[-20:]+payload+vector.seq[:25],topology='linear')
stamp=time.perf_counter();plan=simulate_gibson([GibsonComponent(vector,pcr=False,vector=True),GibsonComponent(oligo,pcr=False,strandedness='single')],method_name='NEBuilder HiFi',overlap=15)
ss_large_ms=round((time.perf_counter()-stamp)*1000,3);assert plan.product.seq==vector.seq+payload
report.update(seconds=round(time.monotonic()-started,3),single_strand_cases=ss_cases,single_strand_rejections=ss_rejections,single_strand_large_bases=len(plan.product),single_strand_large_ms=ss_large_ms)
Path('validation/preview-67-simulation-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
