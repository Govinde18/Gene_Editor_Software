"""Protein documents are independent of DNA models and their coordinate system."""
from dataclasses import dataclass,asdict,field
from collections import Counter
from pathlib import Path
from io import StringIO
import json
import os
import tempfile
from Bio import SeqIO

STANDARD="ACDEFGHIKLMNPQRSTVWY"
ALPHABET=set(STANDARD+"BXZJUO*")


def normalize_protein(text):
    sequence="".join(text.upper().split())
    invalid=set(sequence)-ALPHABET
    if invalid:raise ValueError("Invalid protein symbols: "+", ".join(sorted(invalid)))
    if not sequence:raise ValueError("Enter at least one amino acid.")
    if len(sequence)>100_000:raise ValueError("Protein documents are limited to 100,000 symbols.")
    return sequence


@dataclass(frozen=True)
class ProteinRecord:
    name:str="Protein"
    sequence:str="M"
    description:str=""
    notes:str=""
    origin:str=""
    features:list=field(default_factory=list)

    def __post_init__(self):
        for value in (self.name,self.sequence,self.description,self.notes,self.origin):
            if not isinstance(value,str):raise ValueError("Protein document fields must be text.")
        object.__setattr__(self,"name"," ".join(self.name.split())[:200] or "Protein")
        object.__setattr__(self,"sequence",normalize_protein(self.sequence))
        if len(self.notes)>50_000 or len(self.origin)>50_000 or len(self.description)>2000:
            raise ValueError("Protein notes/origin are limited to 50,000 characters and descriptions to 2,000.")
        if not isinstance(self.features,list) or len(self.features)>5000:raise ValueError('Protein documents support at most 5,000 features')
        if len(json.dumps(self.features,allow_nan=False))>2000000:raise ValueError('Protein feature metadata exceeds 2 MB')
        for f in self.features:
            if not isinstance(f,dict) or not isinstance(f.get('name'),str) or len(f['name'])>300 or type(f.get('start')) is not int or type(f.get('end')) is not int or not 0<=f['start']<f['end']<=len(self.sequence):raise ValueError('Invalid protein feature')
            if not isinstance(f.get('type','region'),str) or len(f.get('type','region'))>100 or len(json.dumps(f,allow_nan=False))>20000:raise ValueError('Invalid protein feature metadata')
            from core.protein_locations import validate_feature_parts
            validate_feature_parts(f,len(self.sequence))
        from copy import deepcopy
        object.__setattr__(self,'features',deepcopy(self.features))


def read_protein(path):
    path=Path(path)
    if path.stat().st_size>5_000_000:raise ValueError("Protein files must be smaller than 5 MB.")
    text=path.read_text(encoding="utf-8-sig")
    if path.suffix.lower() in ('.gp','.genpept','.sw','.swiss'):
        record=SeqIO.read(StringIO(text),'swiss' if path.suffix.lower() in ('.sw','.swiss') else 'genbank')
        return protein_from_record(record)
    if path.suffix.lower()==".ggp":
        data=json.loads(text)
        if not isinstance(data,dict) or data.get("format")!="govinde-protein" or data.get("version")!=1:
            raise ValueError("Unsupported protein document format.")
        fields=data.get("protein")
        if not isinstance(fields,dict):raise ValueError("Missing protein document data.")
        try:return ProteinRecord(**fields)
        except TypeError as error:raise ValueError("Unsupported protein document fields.") from error
    if not text.lstrip().startswith(">"):
        raise ValueError("Choose a protein FASTA file or native .ggp document.")
    records=SeqIO.parse(StringIO(text),"fasta")
    first=next(records,None)
    if first is None or next(records,None) is not None:
        raise ValueError("Open a protein FASTA file containing exactly one record.")
    description=first.description.split(maxsplit=1)
    return ProteinRecord(name=first.id,sequence=str(first.seq),
        description=description[1] if len(description)>1 else "")


def protein_from_record(record):
    from core.protein_locations import location_key
    from Bio.SeqIO.InsdcIO import _insdc_location_string
    import hashlib
    features=[]
    for f in record.features:
        if f.location is None:continue
        if any(p.ref or p.strand==-1 for p in f.location.parts):raise ValueError('Protein features require local, forward residue locations; remote/reverse locations need review')
        try:parts=[[int(p.start),int(p.end)] for p in f.location.parts]
        except (ValueError,TypeError) as exc:raise ValueError('A protein feature has unknown residue bounds; review its location before import') from exc
        a,b=min(p[0] for p in parts),max(p[1] for p in parts)
        if not 0<=a<b<=len(record):raise ValueError('A protein feature is outside the sequence')
        label=next((f.qualifiers[k][0] for k in ('label','region_name','name','product','note') if f.qualifiers.get(k)),f.type)
        feature=dict(name=label,type=f.type,start=a,end=b,qualifiers=f.qualifiers,notes='; '.join(f.qualifiers.get('note',[])))
        if len(parts)>1:feature.update(parts=parts,location_operator=f.location.operator)
        feature['source_location']=dict(text=_insdc_location_string(f.location,len(record)),key=location_key(feature),sequence_sha256=hashlib.sha256(str(record.seq).upper().encode()).hexdigest())
        features.append(feature)
    return ProteinRecord(name=record.id,sequence=str(record.seq),description=record.description[:2000],features=features,
        origin=json.dumps(record.annotations,default=str)[:50000])


def read_protein_collection(path):
    p=Path(path)
    if p.stat().st_size>20000000:raise ValueError('Protein collection exceeds 20 MB')
    fmt='swiss' if p.suffix.lower() in ('.sw','.swiss') else 'genbank' if p.suffix.lower() in ('.gp','.genpept','.gb','.gbk') else 'fasta'
    result=[];total=0
    for record in SeqIO.parse(p,fmt):
        total+=len(record)
        if len(result)>=100 or total>1000000:raise ValueError('Import at most 100 proteins / 1 million total residues')
        result.append(protein_from_record(record))
    if not result:raise ValueError('No protein records were found')
    return result


def export_protein_genpept(record,path):
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature,SimpleLocation
    from core.protein_locations import biopython_location
    r=SeqRecord(Seq(record.sequence),id='_'.join(record.name.split()),name='_'.join(record.name.split())[:16],description=record.description,annotations={'molecule_type':'protein','comment':record.notes})
    for f in record.features:
        qualifiers=dict(f.get('qualifiers',{}),label=[f['name']])
        if 'notes' in f:
            if f['notes']:qualifiers['note']=[f['notes']]
            else:qualifiers.pop('note',None)
        r.features.append(SeqFeature(biopython_location(f,record.sequence),type=f.get('type','Region'),qualifiers=qualifiers))
    out=StringIO();SeqIO.write(r,out,'genbank');_atomic_text(path,out.getvalue())


def _atomic_text(path,text):
    path=Path(path).resolve()
    descriptor,temporary=tempfile.mkstemp(prefix=".protein-save-",dir=path.parent)
    try:
        with os.fdopen(descriptor,"w",encoding="utf-8",newline="\n") as stream:
            stream.write(text)
        os.replace(temporary,path)
    finally:
        if os.path.exists(temporary):os.unlink(temporary)


def save_protein(record,path):
    _atomic_text(path,json.dumps({"format":"govinde-protein","version":1,"protein":asdict(record)},ensure_ascii=False,indent=2))


def export_protein_fasta(record,path):
    identifier="_".join(record.name.split())
    description=" ".join(record.description.split())
    sequence=record.sequence
    _atomic_text(path,f">{identifier}"+(f" {description}" if description else "")+"\n"+
        "\n".join(sequence[index:index+60] for index in range(0,len(sequence),60))+"\n")


def protein_properties(record):
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    text=record.sequence;counts=Counter(text)
    result={"Residues":sum(ch!="*" for ch in text),"Stop symbols":counts["*"]}
    peptide=text[:-1] if text.endswith("*") else text
    if not peptide or set(peptide)-set(STANDARD):
        return result,counts,"Calculated properties require the 20 standard amino acids and no internal stop."
    analysis=ProteinAnalysis(peptide)
    reduced,oxidized=analysis.molar_extinction_coefficient()
    result.update({"Average molecular weight (Da)":analysis.molecular_weight(),
        "Theoretical pI":analysis.isoelectric_point(),"Charge at pH 7":analysis.charge_at_pH(7),
        "GRAVY":analysis.gravy(),"Aromatic fraction":analysis.aromaticity(),
        "Extinction coefficient, reduced (M⁻¹ cm⁻¹)":reduced,
        "Extinction coefficient, disulfides (M⁻¹ cm⁻¹)":oxidized})
    return result,counts,"Computed for an unmodified linear polypeptide. A single terminal stop is excluded."


class ProteinDocument:
    def __init__(self,record,path=None):
        self._states=[record];self._index=0;self.path=str(path) if path else None
        self._saved=record if path else None

    @property
    def record(self):return self._states[self._index]
    @property
    def dirty(self):return self.record!=self._saved
    @property
    def can_undo(self):return self._index>0
    @property
    def can_redo(self):return self._index+1<len(self._states)
    def update(self,record):
        if record==self.record:return
        self._states=self._states[:self._index+1]+[record]
        if len(self._states)>100:self._states.pop(0)
        self._index=len(self._states)-1
    def undo(self):
        if self.can_undo:self._index-=1
    def redo(self):
        if self.can_redo:self._index+=1
    def save(self,path):
        save_protein(self.record,path)
        self.path=str(path);self._saved=self.record


def translate_dna(dna,frame=1,table_id=1):
    from core.sequence import normalize_dna,COMPLEMENT
    from smart_tools.genetic_code import genetic_code
    if frame not in (1,2,3,-1,-2,-3):raise ValueError("Choose a signed reading frame from 1 to 3.")
    dna=normalize_dna(dna)
    if frame<0:dna=dna.translate(COMPLEMENT)[::-1]
    dna=dna[abs(frame)-1:]
    mapping,_,_=genetic_code(table_id)
    length=len(dna)//3*3
    if not length:raise ValueError("This reading frame contains no complete codons.")
    peptide="".join(mapping.get(dna[index:index+3],"X") for index in range(0,length,3))
    return normalize_protein(peptide),len(dna)-length
