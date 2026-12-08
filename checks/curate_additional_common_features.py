"""Reproducibly extract four additional templates from bundled public records.

Requires an explicit output path; it never overwrites the shipping catalogue by
default. Public source bytes, exact feature boundaries and translations are checked.
"""
import sys,json,hashlib,argparse
from pathlib import Path
from copy import deepcopy
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from core.feature_library import FeatureLibrary

ROOT=Path(__file__).resolve().parents[1]
SPECS=[('6xHis affinity tag','EF442785.1',5082,5100,'misc_feature','hexahistidine tag','HHHHHH'),
       ('Thrombin cleavage site (pET)','EF442785.1',5109,5127,'misc_feature','thrombin cleavage site','LVPRGS'),
       ('sacB','EF442785.1',5648,7070,'CDS','sacB',None),
       ('Thrombin cleavage site (GST)','U13853.1',917,935,'misc_feature','encodes thrombin recognition site','LVPRGS')]

def curated_templates():
    source_root=ROOT/'third_party/common_features'
    receipts={r['accession']:r for r in json.loads((source_root/'sources.json').read_text(encoding='utf-8'))}
    result=[]
    for name,accession,start,end,kind,identity,expected in SPECS:
        path=source_root/(accession+'.gb');digest=hashlib.sha256(path.read_bytes()).hexdigest()
        if digest!=receipts[accession]['sha256']:raise ValueError('Public source receipt mismatch: '+accession)
        record=SeqIO.read(path,'genbank')
        matches=[f for f in record.features if f.type==kind and int(f.location.start)==start and int(f.location.end)==end and f.location.strand==1]
        if len(matches)!=1:raise ValueError('Expected one exact public feature: '+name)
        feature=matches[0];q=deepcopy(feature.qualifiers)
        if identity not in ' '.join(str(v) for v in q.values()):raise ValueError('Public feature annotation differs: '+name)
        dna=str(feature.extract(record.seq));table=int(q.get('transl_table',['1'])[0]);protein=str(feature.extract(record.seq).translate(table=table))
        if expected is not None and protein!=expected:raise ValueError('Tag translation differs: '+name)
        if kind=='CDS':
            if protein.rstrip('*')!=q.get('translation',[''])[0]:raise ValueError('Public CDS protein differs: '+name)
        else:
            q['translation']=[protein];q['codon_start']=['1'];q['transl_table']=['1']
            q['gge_peptide_evidence']='Computed in the explicitly annotated public tag frame; sequence identity does not establish activity.'
        q.update(inference='similar to DNA sequence:INSDC:'+accession,citation='https://www.ncbi.nlm.nih.gov/nuccore/'+accession,
                 source_accession=accession,source_region_1based=f'{start+1}..{end}',source_sha256=digest)
        result.append(dict(name=name,type=kind,sequence=dna,color=None,qualifiers=q,
            notes=f'Public INSDC template from {accession}; exact annotated source region {start+1}..{end} (+). '+
            ('Tag translation was computed from these annotated boundaries. ' if kind!='CDS' else 'Coding translation checked against the public qualifier. ')+
            'Exact sequence identity does not establish function, cleavage efficiency, expression or selection performance. Review context.'))
    return result

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True);args=parser.parse_args()
    library=FeatureLibrary.load(ROOT/'third_party/common_features/published.ggefeatures');templates=curated_templates();added=sum(library.add(t) for t in templates);library.save(args.output)
    print(json.dumps(dict(passed=True,added=added,templates=len(library.templates),output=args.output,names=[t['name'] for t in templates]),indent=2))

if __name__=='__main__':main()
