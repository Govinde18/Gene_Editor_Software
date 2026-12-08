"""Generated-DNA annotation preservation across Golden Gate preparation modes."""
import sys,json,random,copy
from pathlib import Path
from datetime import datetime,timezone
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.cloning_annotations import transfer_golden_gate
from cloning.golden_gate import GoldenGateAssembly,TYPE_IIS_ENZYMES
from cloning.golden_gate_design import prepare_golden_gate

def coding(s,f):
    return ''.join(reverse_complement(s.seq[a:b]) if f.strand<0 else s.seq[a:b] for a,b in f.parts or [[f.start,f.end]])

plans=features=primers=0
for enzyme,info in TYPE_IIS_ENZYMES.items():
 for terminal in (False,True):
  for circular in (False,True):
   for count in (1,2,4):
    for seed in range(3):
     rng=random.Random(37000+seed);width=info['overhang'];ends=[s[:width] for s in ['AATG','GCTT','CGCT','TGAC','ACTC']]
     parts=[]
     for i in range(count):
      left=ends[i];right=ends[(i+1)%count] if circular else ends[i+1]
      for attempt in range(100):
       text=''.join(rng.choice('ACGT') for _ in range(90+i*9))
       if terminal:text=left+text+right
       try:prepare_golden_gate([(str(i),text,left,right)],enzyme,terminal_overhangs=terminal)
       except ValueError:continue
       parts.append((str(i),text,left,right));break
      else:raise AssertionError('Could not generate a site-free fixture')
     prepared,_,_=prepare_golden_gate(parts,enzyme,terminal_overhangs=terminal)
     for pcr in (False,True):
      sources=[]
      for i,((name,text,left,right),(prepared_name,amplicon)) in enumerate(zip(parts,prepared)):
       start=0 if pcr else 4+len(info['pattern'])+info['cut_offset']+(0 if terminal else width)
       raw=text if pcr else amplicon
       source=Sequence(name=name,seq=raw,topology='linear',features=[
        Feature(name=name+' forward',type='CDS',start=start+10,end=start+40),
        Feature(name=name+' reverse joined',type='CDS',start=start+30,end=start+75,strand=-1,parts=[[start+60,start+75],[start+30,start+45]]),
        Feature(name=name+' terminal',start=start+len(text)-10,end=start+len(text))],primers=[
        Primer(name=name+' forward oligo',sequence='GGGG'+text[8:28],start=start+8,end=start+28),
        Primer(name=name+' reverse oligo',sequence='CCCC'+reverse_complement(text[-20:]),start=start+len(text)-20,end=start+len(text),strand=-1)])
       sources.append(source)
      order=list(range(count));rng.shuffle(order)
      result=GoldenGateAssembly(enzyme).simulate([prepared[i] for i in order],circular=circular)
      assert result.success,result.issues
      ordered_sources=[sources[i] for i in order];before=copy.deepcopy([s.to_dict() for s in ordered_sources]);product=result.to_sequence(circular=circular)
      transferred=transfer_golden_gate(result,product,ordered_sources,pcr=pcr,terminal_overhangs=terminal)
      assert transferred['features']==3*count and transferred['primers']==2*count,transferred
      for source in ordered_sources:
       for feature in source.features:
        mapped=next(f for f in product.features if f.name==feature.name)
        assert coding(product,mapped)==coding(source,feature)
       for primer in source.primers:
        mapped=next(p for p in product.primers if p.name==primer.name)
        assert mapped.sequence==primer.sequence and mapped.strand==primer.strand
        assert (product.seq*2)[mapped.start:mapped.end]==source.seq[primer.start:primer.end]
      assert [s.to_dict() for s in ordered_sources]==before
      plans+=1;features+=transferred['features'];primers+=transferred['primers']
assert plans==288
report=dict(passed=True,verified_utc=datetime.now(timezone.utc).isoformat(),plans=plans,transferred_features=features,transferred_primers=primers,enzymes=list(TYPE_IIS_ENZYMES),preparations=['Existing Type IIS fragments','PCR design with added fusion bases','PCR design with reused terminal bases'],topologies=['linear','circular'],part_counts=[1,2,4],seeds=3,limits='Generated unambiguous DNA only. Checks coding-order DNA, retained primer binding intervals/ordered oligos, row identities and unchanged inputs; no biochemical yield or experimental efficiency is predicted.')
import argparse
parser=argparse.ArgumentParser();parser.add_argument('--report',default='validation/preview-37-annotation-matrix.json');args=parser.parse_args()
path=Path(args.report);path.write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
