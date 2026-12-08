"""Curate the independently published pEGFP-N1 CMV promoter interval."""
import sys,json,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from core.feature_library import FeatureLibrary
root=Path(__file__).resolve().parents[1];folder=root/'third_party/common_features'

def template():
    source=folder/'U55762.1.gb';record=SeqIO.read(source,'genbank')
    assert record.id=='U55762.1' and len(record)==4733
    digest=hashlib.sha256(source.read_bytes()).hexdigest()
    receipt=next(r for r in json.loads((folder/'sources.json').read_text()) if r['accession']==record.id)
    assert digest==receipt['sha256']
    citation='https://www.synthesisgene.com/vector/pEGFP-N1.pdf'
    return dict(name='CMV immediate-early promoter (pEGFP-N1)',type='promoter',sequence=str(record.seq[:589]),color=None,
        qualifiers={'citation':citation,'source_accession':record.id,'source_region_1based':'1..589 (+)','source_sha256':digest,'inference':'similar to DNA sequence:INSDC:U55762.1; interval from CLONTECH pEGFP-N1 Vector Information'},
        notes='Human CMV immediate-early promoter region, pEGFP-N1 vector bases 1–589 (+), as specified by the manufacturer Vector Information sheet (page 2). DNA from versioned public INSDC record U55762.1. This is the full published interval, including upstream regulatory sequence; sequence identity does not establish promoter activity. Reviewed 2026-12-06.')

if __name__=='__main__':
    library=FeatureLibrary.load(folder/'published.ggefeatures');print('Added',library.add(template()));library.save(folder/'published.ggefeatures')
