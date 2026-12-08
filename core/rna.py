"""Independent RNA documents and local ViennaRNA structure predictions."""
from dataclasses import dataclass,field,asdict
from pathlib import Path
from io import StringIO
import hashlib,json,math
from Bio import SeqIO
from core.protein import _atomic_text


def normalize_rna(text):
    value=''.join(text.upper().split())
    if not value or len(value)>100_000 or set(value)-set('ACGUNRYSWKMBDHV'):raise ValueError('Use 1–100,000 RNA symbols; U is retained and DNA T requires explicit transcription')
    return value


def rna_hash(text):return hashlib.sha256(text.encode('ascii')).hexdigest()


def paired_positions(structure):
    stack=[];pairs=[]
    for i,s in enumerate(structure):
        if s=='(':stack.append(i)
        elif s==')':
            if not stack:raise ValueError('Unbalanced dot-bracket structure')
            pairs.append([stack.pop(),i])
        elif s!='.':raise ValueError('Only pseudoknot-free dot-bracket structures are supported')
    if stack:raise ValueError('Unbalanced dot-bracket structure')
    return sorted(pairs)


@dataclass
class RNARecord:
    name:str='RNA'
    sequence:str='A'
    notes:str=''
    analysis:dict=field(default_factory=dict)

    def __post_init__(self):
        self.sequence=normalize_rna(self.sequence)
        if not isinstance(self.name,str) or not isinstance(self.notes,str) or len(self.name)>200 or len(self.notes)>50_000:raise ValueError('Invalid RNA document metadata')
        if not isinstance(self.analysis,dict) or len(json.dumps(self.analysis,allow_nan=False))>3_000_000:raise ValueError('Invalid RNA analysis data')
        if self.analysis:
            if self.analysis.get('reference_sha256')!=rna_hash(self.sequence) or len(self.analysis.get('structure',''))!=len(self.sequence):raise ValueError('RNA analysis belongs to another sequence')
            paired_positions(self.analysis['structure'])
            for key in ('mfe_kcal_mol','temperature_c','salt_m'):
                v=self.analysis.get(key)
                if type(v) not in (float,int) or not math.isfinite(v):raise ValueError('Invalid saved RNA model values')
            for key in ('engine','model'):
                if not isinstance(self.analysis.get(key),str) or len(self.analysis[key])>500:raise ValueError('Invalid RNA engine metadata')
            probabilities=self.analysis.get('pair_probabilities',[])
            if not isinstance(probabilities,list) or len(probabilities)>20_000:raise ValueError('Invalid RNA probability list')
            for pair in probabilities:
                if not isinstance(pair,list) or len(pair)!=3 or type(pair[0]) is not int or type(pair[1]) is not int or not 0<=pair[0]<pair[1]<len(self.sequence) or type(pair[2]) not in (float,int) or not math.isfinite(pair[2]) or not 0<=pair[2]<=1:raise ValueError('Invalid RNA base-pair probability')

    def to_dict(self):return asdict(self)

    @classmethod
    def from_dict(cls,data):
        if not isinstance(data,dict):raise ValueError('Invalid RNA document record')
        try:return cls(**data)
        except TypeError as exc:raise ValueError('Invalid RNA document fields') from exc


def load_rna(path):
    path=Path(path)
    if path.stat().st_size>5_000_000:raise ValueError('RNA document exceeds 5 MB')
    text=path.read_text(encoding='utf-8-sig')
    if path.suffix.lower()=='.ggrna':
        data=json.loads(text)
        if not isinstance(data,dict) or data.get('format')!='gge-rna' or data.get('version')!=1:raise ValueError('Unsupported RNA document')
        return RNARecord.from_dict(data.get('record'))
    record=SeqIO.read(StringIO(text),'fasta')
    return RNARecord(record.id,str(record.seq),record.description)


def save_rna(record,path):_atomic_text(path,json.dumps(dict(format='gge-rna',version=1,record=record.to_dict()),ensure_ascii=False,indent=2))


def fold_rna(sequence,temperature=37.0,salt_m=1.021,ensemble=True):
    from core.distribution_profile import rna_folding_available
    if not rna_folding_available():raise ValueError('RNA folding is unavailable in this distribution. RNA editing and viewing saved structures remain available.')
    import RNA
    sequence=normalize_rna(sequence)
    if set(sequence)-set('ACGU'):raise ValueError('RNA folding requires unambiguous A/C/G/U')
    if len(sequence)>(1000 if ensemble else 2000):raise ValueError('Limit RNA folding to 1,000 bases with ensemble or 2,000 for MFE only')
    if not math.isfinite(temperature) or not 0<=temperature<=100 or not math.isfinite(salt_m) or not .01<=salt_m<=2:raise ValueError('Choose 0–100 °C and 0.01–2 M monovalent salt')
    md=RNA.md();md.temperature=temperature;md.salt=salt_m
    fc=RNA.fold_compound(sequence,md);structure,energy=fc.mfe()
    result=dict(reference_sha256=rna_hash(sequence),structure=structure,mfe_kcal_mol=float(energy),pairs=paired_positions(structure),
                temperature_c=temperature,salt_m=salt_m,engine='ViennaRNA '+RNA.__version__,model='Default Turner RNA parameters; pseudoknot-free single strand')
    if ensemble:
        fc.exp_params_rescale(energy);_,free=fc.pf();centroid,distance=fc.centroid();matrix=fc.bpp()
        probabilities=[[i,j,float(matrix[i+1][j+1])] for i in range(len(sequence)) for j in range(i+1,len(sequence)) if matrix[i+1][j+1]>=.01]
        result.update(ensemble_free_energy=float(free),centroid=centroid,centroid_distance=float(distance),pair_probabilities=probabilities[:20_000],probability_threshold=.01)
    return result
