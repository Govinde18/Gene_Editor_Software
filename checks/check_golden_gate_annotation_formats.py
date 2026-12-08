"""Save/reopen new origin-spanning annotations in supported document workflows."""
import sys,json,tempfile,random
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.cloning_annotations import transfer_golden_gate,load_cloning_source
from cloning.golden_gate_design import prepare_golden_gate
from cloning.golden_gate import GoldenGateAssembly

def dna(seed):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(90))
def coding(s,f):return ''.join(reverse_complement(s.seq[a:b]) if f.strand<0 else s.seq[a:b] for a,b in f.parts or [[f.start,f.end]])
one='AATG'+dna(11)+'GCTT';two='GCTT'+dna(12)+'AATG';sources=[]
for name,text in [('A',one),('B',two)]:
    sources.append(Sequence(name=name,seq=text,topology='linear',features=[Feature(name=name+' closing feature',type='CDS',start=len(text)-12,end=len(text),strand=-1)],primers=[Primer(name=name+' closing primer',sequence='CCCC'+reverse_complement(text[-20:]),start=len(text)-20,end=len(text),strand=-1)]))
prepared,_,_=prepare_golden_gate([('A',one,'AATG','GCTT'),('B',two,'GCTT','AATG')],terminal_overhangs=True)
result=GoldenGateAssembly().simulate(prepared);assert result.success
product=result.to_sequence();transfer_golden_gate(result,product,sources,pcr=True,terminal_overhangs=True)
assert len(product.features[-1].parts)==2 and product.primers[-1].end>len(product)
checks=[]
with tempfile.TemporaryDirectory() as folder:
    for extension in ('.gge','.dna','.gb'):
        path=Path(folder)/('product'+extension);writer=CoreEngine();writer.set_sequence(product.clone());writer.save(str(path))
        reader=CoreEngine();reopened=reader.load_file(str(path))
        imported=load_cloning_source(str(path))
        assert len(imported.primers)==len(product.primers)
        assert reopened.seq==product.seq and reopened.topology==product.topology
        for feature in product.features:
            restored=next(f for f in reopened.features if f.name==feature.name)
            assert coding(reopened,restored)==coding(product,feature)
        for primer in product.primers:
            restored=next(p for p in reopened.primers if p.name==primer.name)
            assert (restored.sequence,restored.start,restored.end,restored.strand)==(primer.sequence,primer.start,primer.end,primer.strand)
        checks.append(extension+' save/reopen retains coding-order feature DNA and origin-spanning primer sites'+(' through the primer sidecar' if extension=='.gb' else ''))
report=dict(passed=True,checks=checks,limits='GenBank primer records use the application primer sidecar; the standalone GenBank sequence file does not contain that separate primer list. Third-party application interoperability was not tested.')
import argparse
parser=argparse.ArgumentParser();parser.add_argument('--report',default='validation/preview-37-annotation-formats.json');args=parser.parse_args()
Path(args.report).write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
