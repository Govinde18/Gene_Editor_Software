"""Explicit accession-only EFetch; no local sequence is uploaded."""
import re,json,urllib.request,urllib.parse
from io import StringIO
from Bio import SeqIO


def fetch_records(accessions,molecule='DNA',email=''):
    if molecule not in ('DNA','RNA','protein') or not isinstance(accessions,list) or not 1<=len(accessions)<=20:raise ValueError('Choose DNA/RNA/protein and 1–20 accession identifiers')
    if any(not isinstance(a,str) or not re.fullmatch(r'[A-Za-z0-9_.]{1,40}',a) for a in accessions):raise ValueError('Enter accession identifiers, not sequences or URLs')
    if not isinstance(email,str) or len(email)>200:raise ValueError('Invalid contact email')
    db='protein' if molecule=='protein' else 'nuccore';fmt='gp' if molecule=='protein' else 'gbwithparts'
    params=dict(db=db,id=','.join(accessions),rettype=fmt,retmode='text',tool='GovindeGeneEditor')
    if email:params['email']=email
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(params)
    request=urllib.request.Request(url,headers={'User-Agent':'GovindeGeneEditor/preview (accession import)'})
    with urllib.request.urlopen(request,timeout=30) as response:raw=response.read(10000001)
    if len(raw)>10000000:raise ValueError('NCBI response exceeds 10 MB; request smaller records')
    return records_from_genbank(raw.decode('utf-8'),molecule,source=url)


def records_from_genbank(text,molecule='DNA',source='NCBI EFetch'):
    records=list(SeqIO.parse(StringIO(text),'genbank'))
    if not records or len(records)>20 or sum(len(r) for r in records)>2000000:raise ValueError('NCBI import supports up to 20 records / 2 million symbols')
    result=[]
    for r in records:
        if len(r)>500000:raise ValueError('Import records up to 500,000 symbols')
        if molecule=='protein':
            from core.protein import protein_from_record
            from dataclasses import replace
            record=protein_from_record(r);origin=json.loads(record.origin);origin['ncbi_import']=dict(accession=r.id,source=source)
            record=replace(record,origin=json.dumps(origin));result.append(dict(kind='protein',record=record.__dict__))
        elif molecule=='RNA':
            from core.rna import RNARecord
            record=RNARecord(name=r.id,sequence=str(r.seq).upper().replace('T','U'),notes=r.description+'\nSource: '+source);result.append(dict(kind='rna',record=record.to_dict()))
        else:
            from core.file_io.genbank_parser import sequence_from_record
            record=sequence_from_record(r);record.file_metadata['ncbi_import']=dict(accession=r.id,source=source)
            result.append(dict(kind='dna',record=record.to_dict()))
    return result
