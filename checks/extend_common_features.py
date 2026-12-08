"""Reproducible additions from versioned public records and published coordinates."""
from pathlib import Path
import hashlib,json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from core.feature_library import FeatureLibrary
ROOT=Path(__file__).resolve().parents[1]
PUC19_MAP='https://www.neb.com/-/media/nebus/page-images/tools-and-resources/interactive-tools/dna-sequences-and-maps/puc19_map.pdf'

def add_curated_puc19(library,folder):
    record=SeqIO.read(folder/'L09137.2.gb','genbank')
    assert record.id=='L09137.2' and len(record)==2686
    for name,kind,start,end in [('lacZ-alpha','CDS',146,469),('pMB1 origin (pUC variant)','rep_origin',867,1455),('bla','CDS',1626,2486)]:
        dna=str(record.seq[start-1:end].reverse_complement()).upper()
        if kind=='CDS':record.seq[start-1:end].reverse_complement().translate(table=11,cds=True)
        library.add(dict(name=name,type=kind,sequence=dna,qualifiers={'citation':PUC19_MAP,'source_accession':'L09137.2','source_region_1based':f'{end}..{start}','inference':'similar to DNA sequence:INSDC:L09137.2; coordinates:NEB pUC19 map',**({'codon_start':['1'],'transl_table':['11']} if kind=='CDS' else {})},notes=f'pUC19 template from public record L09137.2, reverse-strand bases {start}–{end}; coordinates reviewed against the NEB pUC19 map on 2026-11-18. Exact identity is a sequence match, not functional validation.'))

def main():
    folder=ROOT/'third_party/common_features';library=FeatureLibrary.load(folder/'published.ggefeatures')
    r=SeqIO.read(folder/'U55762.1.gb','genbank');assert r.id=='U55762.1'
    for f in r.features:
        if f.type!='CDS' or len(f.location.parts)!=1:continue
        name=f.qualifiers.get('gene',f.qualifiers.get('product',['CDS']))[0]
        library.add(dict(name=name,type='CDS',sequence=str(f.extract(r.seq)),qualifiers={**f.qualifiers,'citation':'https://www.ncbi.nlm.nih.gov/nuccore/U55762.1','inference':'similar to DNA sequence:INSDC:U55762.1'},notes=f'Public INSDC U55762.1 feature {f.location}; reviewed 2026-11-18. Review identity and context before annotation.'))
    for accession in ['EF442785.1','U13853.1']:
        record=SeqIO.read(folder/(accession+'.gb'),'genbank');assert record.id==accession
        for f in record.features:
            if f.type not in ('CDS','rep_origin','regulatory','protein_bind') or len(f.location.parts)!=1:continue
            if f.qualifiers.get('gene')==['sacB']:continue
            dna=str(f.extract(record.seq)).upper()
            if not 15<=len(dna)<=5000 or set(dna)-set('ACGT'):continue
            kind=f.qualifiers.get('regulatory_class',[f.type])[0] if f.type=='regulatory' else f.type
            name=next((f.qualifiers[k][0] for k in ('gene','standard_name','product','note','bound_moiety') if f.qualifiers.get(k)),f.type)
            if f.type=='regulatory':name=('T7' if f.qualifiers.get('note')==['T7'] else name)+' '+kind
            if f.type=='protein_bind':name='lac operator (repressor binding)'
            library.add(dict(name=name,type=kind,sequence=dna,qualifiers={**f.qualifiers,'citation':'https://www.ncbi.nlm.nih.gov/nuccore/'+accession,'inference':'similar to DNA sequence:INSDC:'+accession},notes=f'Public INSDC {accession} region {f.location}; reviewed 2026-11-18. Exact sequence matches require contextual review.'))
    add_curated_puc19(library,folder);library.save(folder/'published.ggefeatures')
    sources=json.loads((folder/'sources.json').read_text(encoding='utf-8'))
    for accession in ['U55762.1','M77789.2','EF442785.1','U13853.1']:
        if not any(s['accession']==accession for s in sources):sources.append(dict(accession=accession,url='https://www.ncbi.nlm.nih.gov/nuccore/'+accession,sha256=hashlib.sha256((folder/(accession+'.gb')).read_bytes()).hexdigest()))
    (folder/'sources.json').write_text(json.dumps(sources,indent=2),encoding='utf-8')
    print(len(library.templates),'public templates:',', '.join(t['name'] for t in library.templates))
if __name__=='__main__':main()
