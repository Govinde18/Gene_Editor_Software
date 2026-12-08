"""Generated-DNA homology annotation, coding-order and primary-site validation."""
import sys,json,copy
from pathlib import Path
from datetime import datetime,timezone
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from core.cloning_annotations import transfer_segments
from core.primers import reverse_complement
from cloning.homology import plan_homology
from smart_tools.translation_exceptions import translated_codons
from tests.test_homology_annotations import vector,donor,dna,coding,binding
plans=features=primers=proteins=0
for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
 for preparation,allocation in [('Opened vector','Downstream tails'),('PCR amplify vector','Downstream tails'),('PCR amplify vector','Split across primers')]:
  for reverse in (False,True):
   for a,b in [(0,0),(100,140)]:
    for lo,hi in [(0,160),(20,150)]:
     for count in (1,2,4):
      for seed in range(2):
       v=vector();v.seq=dna(38100+seed,len(v))
       for p in v.primers:
        span=p.end-p.start;reference=(v.seq*2)[p.start:p.end];p.sequence=p.sequence[:-span]+(reverse_complement(reference) if p.strand<0 else reference)
       sources=[];prepared=[]
       for i in range(count):
        source=donor();source.name=f'Donor {i+1}';source.seq=dna(38200+seed*10+i,len(source))
        for f in source.features:f.name=f'{i}: '+f.name
        for p in source.primers:
         p.name=f'{i}: '+p.name;span=p.end-p.start;reference=source.seq[p.start:p.end];p.sequence=p.sequence[:-span]+(reverse_complement(reference) if p.strand<0 else reference)
        selected=source.seq[lo:hi];template=Sequence(name=source.name,seq=reverse_complement(selected) if reverse else selected,topology='linear')
        transfer_segments(source,template,[(lo,hi,0,-1 if reverse else 1)])
        sources.append(source);prepared.append(template)
       before=[copy.deepcopy(s.to_dict()) for s in [v,*sources]]
       plan=plan_homology(v,[(s.name,s.seq) for s in prepared],a,b,method=method,preparation=preparation,allocation=allocation)
       product=plan.product;position=a
       for original,template in zip(sources,prepared):
        counts=transfer_segments(template,product,[(0,len(template),position,1)]);position+=len(template)
        assert counts['features']==len(template.features) and counts['primers']==len(template.primers)
        for f in template.features:
         old=next(q for q in original.features if q.name==f.name);new=next(q for q in product.features if q.name==f.name)
         assert coding(original,old)==coding(product,new)
         if old.type=='CDS':
          assert [aa for aa,pos in translated_codons(original,old)]==[aa for aa,pos in translated_codons(product,new)];proteins+=1
        for p in template.primers:
         old=next(q for q in original.primers if q.name==p.name);new=next(q for q in product.primers if q.name==p.name)
         assert old.sequence==new.sequence and binding(original,old)==binding(product,new)
        features+=counts['features'];primers+=counts['primers']
       for p in product.primers[:plan.annotation_counts['vector']['primers']]:
        old=next(q for q in v.primers if q.name==p.name);assert p.sequence==old.sequence and binding(product,p)==binding(v,old)
       assert product.seq==v.seq[:a]+''.join(s.seq for s in prepared)+v.seq[b:]
       assert [s.to_dict() for s in [v,*sources]]==before
       plans+=1
assert plans==432
report=dict(passed=True,verified_utc=datetime.now(timezone.utc).isoformat(),plans=plans,retained_donor_features=features,retained_donor_primers=primers,protein_comparisons=proteins,methods=['Gibson','In-Fusion','NEBuilder HiFi'],limits='Generated unambiguous DNA only; 1/2/4 donors, two seeds, full/cropped and forward/reverse templates, insertion/replacement, opened/PCR vectors and two overlap allocations. Verifies coding-order DNA, amino-acid sequences, primary binding DNA/ordered oligos and unchanged inputs. Does not predict experimental yield or primer specificity outside these templates.')
Path('validation/preview-38-annotation-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
