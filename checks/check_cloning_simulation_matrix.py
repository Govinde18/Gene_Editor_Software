"""Cross-check assembly-designed primers through the independent PCR planner."""
import sys,json,random
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from cloning.homology import plan_homology
from cloning.pcr_workflows import primer_pcr
from cloning.golden_gate_design import prepare_golden_gate
from cloning.golden_gate import GoldenGateAssembly,TYPE_IIS_ENZYMES
from core.designed_primer_review import primer_review
from core.primers import reverse_complement
from datetime import datetime,timezone
checks=[];pcr_count=0;homology_count=0;golden_count=0
for seed in range(4):
 rng=random.Random(35000+seed)
 dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
 vector=Sequence(name='Generated vector',seq=dna(500),topology='circular')
 for count in (1,2,4):
  inserts=[(f'Generated insert {i+1}',dna(100+i*15)) for i in range(count)]
  for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
   for preparation,allocation in [('Opened vector','Downstream tails'),('PCR amplify vector','Downstream tails'),('PCR amplify vector','Split across primers')]:
    plan=plan_homology(vector,inserts,110,150,overlap=20,method=method,preparation=preparation,allocation=allocation)
    expected=vector.seq[:110]+''.join(s for _,s in inserts)+vector.seq[150:]
    assert plan.product.seq==expected
    templates=[(vector.name,vector.seq[150:]+vector.seq[:110])]+inserts
    primer_index=0
    for i,(name,template) in enumerate(templates):
     if i==0 and preparation=='Opened vector':assert plan.pcr_products[i]==template;continue
     f,r=plan.primers[primer_index:primer_index+2];primer_index+=2
     primer_review(f,name,template,1);primer_review(r,name,template,-1)
     simulated,report=primer_pcr(Sequence(seq=template,topology='linear'),f.sequence,r.sequence,len(f.annealing_region),len(r.annealing_region),max_mismatches=0,anchor=12)
     assert simulated.seq==plan.pcr_products[i];pcr_count+=1
    assert primer_index==len(plan.primers)
    homology_count+=1
checks.append('108 homology plans preserve the exact intended product across three methods, vector preparations, overlap allocations and insert counts')
for seed in range(2):
 rng=random.Random(35500+seed)
 for enzyme,info in TYPE_IIS_ENZYMES.items():
  if enzyme not in ('BsaI','BsmBI','BbsI','SapI'):continue
  width=info['overhang'];ends=['GACT','ATGC','CGTA','TTAC'] if width==4 else ['AAT','GCC','TCG','CTA']
  for terminal in (False,True):
   for count in (2,4):
    parts=[]
    for i in range(count):
     while True:
      body=''.join(rng.choice('ACGT') for _ in range(90+i*10));raw=ends[i]+body+ends[(i+1)%count] if terminal else body
      if info['pattern'] not in raw and reverse_complement(info['pattern']) not in raw:break
     parts.append((f'Generated fragment {i+1}',raw,ends[i],ends[(i+1)%count]))
    prepared,primers,warnings=prepare_golden_gate(parts,enzyme,terminal_overhangs=terminal)
    for i,(name,template,_,_) in enumerate(parts):
     f,r=primers[2*i:2*i+2];primer_review(f,name,template,1);primer_review(r,name,template,-1)
     simulated,_=primer_pcr(Sequence(seq=template,topology='linear'),f.sequence,r.sequence,len(f.annealing_region),len(r.annealing_region),max_mismatches=0,anchor=12)
     assert simulated.seq==prepared[i][1];pcr_count+=1
    result=GoldenGateAssembly(enzyme).simulate(prepared,circular=True)
    assert result.success,(enzyme,result.issues)
    expected_length=sum(len(raw) for _,raw,_,_ in parts)+(-1 if terminal else 1)*count*width
    assert len(result.to_sequence(circular=True))==expected_length
    golden_count+=1
checks.append('32 Golden Gate plans reconstruct every prepared PCR template and verify circular product lengths for four Type IIS enzymes and both fusion-base conventions')
def rejected(call):
 try:call()
 except ValueError:return 1
 raise AssertionError('Invalid input was unexpectedly accepted')
v=Sequence(seq='ACGT'*125,topology='circular');donor=[('Generated donor','ACGT'*30)]
guards=sum(rejected(call) for call in [
 lambda:plan_homology(v,donor,50,70,junction_lengths=[20]),
 lambda:plan_homology(v,donor,50,70,allocation='Split across primers'),
 lambda:plan_homology(Sequence(seq='N'+'ACGT'*125,topology='circular'),donor,50,70),
 lambda:plan_homology(v,[('Short','ACGT'*5)],50,70),
 lambda:prepare_golden_gate([('Internal site','ACGT'*10+'GGTCTC'+'ACGT'*10,'AATG','GCTT')],'BsaI'),
 lambda:prepare_golden_gate([('Wrong ends','ACGT'*30,'AATG','GCTT')],'BsaI',terminal_overhangs=True),
 lambda:prepare_golden_gate([('Wrong overhang','ACGT'*30,'AAA','GCTT')],'BsaI'),
 lambda:primer_pcr(v,'N'*20,'ACGT'*5,max_mismatches=0)])
assert guards==8
checks.append('Eight invalid-input scenarios are rejected, including ambiguous templates, invalid overlap allocation, internal Type IIS sites and incompatible terminal bases')
report=dict(passed=True,verified_utc=datetime.now(timezone.utc).isoformat(),homology_plans=homology_count,golden_gate_plans=golden_count,independent_pcr_products=pcr_count,invalid_input_guards=guards,checks=checks,limits=['Generated unambiguous DNA only; no experimental yield, efficiency or biochemical validation.','The existing independent PCR planner verifies primer reconstruction; neither model guarantees specificity on sequences outside the supplied template.'])
assert homology_count==108 and golden_count==32
path=Path('validation/cloning-simulation-matrix-2026-11-23.json');path.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
