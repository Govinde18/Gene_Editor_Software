"""Save/reopen annotated homology products, duplicate primers and native history."""
import sys,json,tempfile,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import reverse_complement
from core.cloning_annotations import transfer_segments
from cloning.homology import plan_homology
from tests.test_homology_annotations import vector,donor,coding,binding
v=vector();d=donor();template=Sequence(name=d.name,seq=reverse_complement(d.seq[20:150]),topology='linear')
transfer_segments(d,template,[(20,150,0,-1)])
plan=plan_homology(v,[(template.name,template.seq)],100,140);counts=transfer_segments(template,plan.product,[(0,len(template),100,1)]);plan.annotation_counts['donor']=counts
product=plan.product;product.comments=plan.report();assert len(product.primers)==6
checks=[]
with tempfile.TemporaryDirectory() as folder:
 for extension in ('.gge','.dna','.gb'):
  path=str(Path(folder)/('homology'+extension));writer=CoreEngine();writer.set_sequence(product.clone());writer.checkpoint_construct('Reviewed annotated product');history=copy.deepcopy(writer.experiment_history);writer.save(path)
  reader=CoreEngine();restored=reader.load_file(path)
  assert restored.seq==product.seq and restored.topology==product.topology
  assert len(restored.primers)==6
  for name in {p.name for p in product.primers}:
   old=[p for p in product.primers if p.name==name];new=[p for p in restored.primers if p.name==name];assert len(old)==len(new)
   for a,b in zip(old,new):assert (a.sequence,a.start,a.end,a.strand)==(b.sequence,b.start,b.end,b.strand) and binding(product,a)==binding(restored,b)
  for f in product.features:
   mapped=next(q for q in restored.features if q.name==f.name);assert coding(product,f)==coding(restored,mapped),(extension,f.name)
  if extension=='.gge':assert reader.experiment_history==history
  checks.append(extension+' retains joined coding DNA, duplicate oligos and circular-origin binding sites'+(' plus linked construct history' if extension=='.gge' else ''))
report=dict(passed=True,checks=checks,limits='GenBank primer records require their matching application sidecar. Native GGE retains the linked graph. Save/reopen checks use this application, not a third-party reader.')
Path('validation/preview-38-annotation-formats.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
