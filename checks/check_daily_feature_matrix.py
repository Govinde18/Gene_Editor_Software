"""Check every local reference extract without copying it into the application."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.feature_sources import read_feature_reference,installed_library_path
from core.feature_library import FeatureLibrary,template_from_feature
from core.sequence import Sequence,COMPLEMENT
path=installed_library_path();assert path is not None
library,report=read_feature_reference(path);failures=[];cases=0;started=time.perf_counter()
codes=dict(zip('RYSWKMBDHVN',['A','C','C','A','G','A','C','A','A','A','A']))
for template in library.templates:
    concrete=''.join(codes.get(c,c) for c in template['sequence']);single=FeatureLibrary([template])
    for strand in (1,-1):
        for circular in (False,True):
            text='AAA'+concrete+'CCC'
            if strand<0:text=text.translate(COMPLEMENT)[::-1]
            if circular:text=text[7:]+text[:7]
            source=Sequence(seq=text,topology='circular' if circular else 'linear');hits=single.detect(source)
            cases+=1
            if not any(template_from_feature(source,f)['sequence']==concrete for f in hits):
                failures.append(dict(name=template['name'],strand=strand,circular=circular))
value=dict(passed=not failures,source_entries=report['source_features'],unique_templates=len(library.templates),skipped=report['skipped'],cases=cases,short_templates=sum(len(t['sequence'])<15 for t in library.templates),iupac_templates=sum(bool(set(t['sequence'])-set('ACGT')) for t in library.templates),source_sha256=report['sha256'],failures=failures,seconds=time.perf_counter()-started,scope='All local DNA reference extracts roundtrip both orientations and circular origins; IUPAC references use compatible concrete targets. This verifies interoperability, not every SnapGene detection heuristic or biological function.')
Path('validation/preview-78-local-reference-matrix.json').write_text(json.dumps(value,indent=2),encoding='utf-8');print(json.dumps(value));assert value['passed']
