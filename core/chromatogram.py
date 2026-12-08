"""ABI/AB1 chromatogram import; trace channels follow the file's dye order."""
from dataclasses import dataclass,field,replace,asdict
from pathlib import Path
import json,math,struct,time
from Bio import SeqIO
from .sequence import normalize_dna

@dataclass
class Chromatogram:
    name: str
    sequence: str
    peaks: list
    qualities: list
    channels: dict
    source: str = "ABI sequencing file"
    edits:list=field(default_factory=list)
    metadata:dict=field(default_factory=dict)

    def __post_init__(self):
        self.sequence=normalize_dna(self.sequence)
        if not self.sequence or len(self.sequence)>50000 or set(self.channels)!=set('ACGT'):raise ValueError('Invalid chromatogram sequence/channels')
        sizes=[len(v) for v in self.channels.values()]
        if not sizes or min(sizes)<1 or len(set(sizes))!=1 or sizes[0]>2000000:raise ValueError('Trace channels must have equal lengths up to 2 million samples')
        if len(self.peaks)!=len(self.sequence) or any(type(v) is not int or not 0<=v<sizes[0] for v in self.peaks) or self.peaks!=sorted(self.peaks):raise ValueError('Invalid called peak positions')
        if self.qualities and (len(self.qualities)!=len(self.sequence) or any(v is not None and (type(v) is not int or not 0<=v<=100) for v in self.qualities)):raise ValueError('Invalid base quality values')
        if not isinstance(self.edits,list) or len(self.edits)>10000:raise ValueError('Too many recorded trace edits')
        if not isinstance(self.metadata,dict) or len(json.dumps(self.metadata,allow_nan=False))>5000000:raise ValueError('Trace metadata exceeds 5 MB')
        if any(not isinstance(v,(int,float)) or not math.isfinite(v) or abs(v)>1000000000 for values in self.channels.values() for v in values):raise ValueError('Invalid trace amplitudes')

def from_abi_record(record):
    raw = record.annotations.get("abif_raw", {})
    order = raw.get("FWO_1", b"GATC")
    if isinstance(order, bytes): order = order.decode("ascii")
    order = order.strip("\x00")
    if len(order)!=4 or set(order)!=set("ACGT"):
        raise ValueError("ABI file has an unsupported dye/channel order")
    channels = {base:list(raw.get(f"DATA{9+i}", [])) for i,base in enumerate(order)}
    if not all(channels.values()) or len(set(map(len,channels.values())))!=1:
        raise ValueError("ABI file does not contain four equal-length processed trace channels")
    sequence = normalize_dna(str(record.seq))
    peaks = list(raw.get("PLOC2", raw.get("PLOC1", [])))
    if len(peaks)!=len(sequence) or any(not 0<=int(p)<len(channels["A"]) for p in peaks):
        raise ValueError("ABI base calls and peak coordinates are inconsistent")
    if peaks != sorted(peaks): raise ValueError("ABI peak positions are not sorted")
    qualities = list(record.letter_annotations.get("phred_quality", []))
    if qualities and len(qualities)!=len(sequence): raise ValueError("ABI quality scores are inconsistent")
    return Chromatogram(record.id, sequence, list(map(int,peaks)), qualities, channels)

def load_chromatogram(path):
    path=Path(path)
    if path.stat().st_size>60000000:raise ValueError('Trace file exceeds 60 MB')
    if path.suffix.lower()=='.ggetrace':
        data=json.loads(path.read_text(encoding='utf-8'))
        if not isinstance(data,dict) or data.get('format')!='gge-trace' or data.get('version')!=1:raise ValueError('Unsupported native trace document')
        try:return Chromatogram(**data['trace'])
        except (KeyError,TypeError) as exc:raise ValueError('Invalid native trace document') from exc
    if path.suffix.lower()=='.scf':return load_scf(path)
    return from_abi_record(SeqIO.read(path, "abi"))

def trim_calls(trace, min_quality=20):
    """Trim terminal low-quality calls; preserve internal ambiguity/low quality."""
    if not trace.qualities: raise ValueError("This file has no base quality scores")
    good = [i for i,q in enumerate(trace.qualities) if q is not None and q>=min_quality]
    if not good: raise ValueError("No bases meet the selected quality threshold")
    return good[0], good[-1]+1


def save_chromatogram(trace,path):
    from core.protein import _atomic_text
    text=json.dumps(dict(format='gge-trace',version=1,trace=asdict(trace)),separators=(',',':'))
    if len(text.encode())>60000000:raise ValueError('Native trace exceeds 60 MB')
    _atomic_text(path,text)


def correct_call(trace,index,base):
    base=normalize_dna(base)
    if not 0<=index<len(trace.sequence) or len(base)!=1:raise ValueError('Choose one called base and one IUPAC replacement')
    if trace.sequence[index]==base:return trace
    qualities=list(trace.qualities)
    if qualities:qualities[index]=None
    return replace(trace,sequence=trace.sequence[:index]+base+trace.sequence[index+1:],qualities=qualities,
        edits=trace.edits+[dict(operation='correct_call',index=index,old=trace.sequence[index],new=base,time=time.time(),quality='unknown after manual correction')])


def delete_calls(trace,start,end):
    if not 0<=start<end<=len(trace.sequence) or end-start==len(trace.sequence):raise ValueError('Choose a nonempty range while retaining at least one call')
    return replace(trace,sequence=trace.sequence[:start]+trace.sequence[end:],peaks=trace.peaks[:start]+trace.peaks[end:],qualities=trace.qualities[:start]+trace.qualities[end:] if trace.qualities else [],
        edits=trace.edits+[dict(operation='delete_calls',start=start,end=end,time=time.time())])


def load_scf(path):
    raw=Path(path).read_bytes()
    if len(raw)<128 or raw[:4]!=b'.scf':raise ValueError('Invalid SCF trace header')
    samples,offset,bases,clipleft,clipright,base_offset,comments,comment_offset=struct.unpack_from('>8I',raw,4)
    version=raw[36:40];sample_size=struct.unpack_from('>I',raw,40)[0]
    if sample_size not in (1,2) or not 1<=samples<=2000000 or not 1<=bases<=50000 or offset<128 or base_offset<128 or offset+samples*4*sample_size>len(raw) or base_offset+bases*12>len(raw):raise ValueError('Invalid SCF data bounds')
    if not (version.startswith(b'2.') or version.startswith(b'3.')):raise ValueError('Only SCF 2.x/3.x traces are supported')
    values=list(struct.unpack_from('>'+str(samples*4)+('B' if sample_size==1 else 'H'),raw,offset));channels={}
    if version.startswith(b'3.'):
        modulus=1<<(8*sample_size)
        for i,base in enumerate('ACGT'):
            data=values[i*samples:(i+1)*samples]
            for _ in range(2):
                last=0
                for j,value in enumerate(data):last=(last+value)%modulus;data[j]=last
            channels[base]=data
        peaks=list(struct.unpack_from('>'+str(bases)+'I',raw,base_offset));prob=[raw[base_offset+4*bases+i*bases:base_offset+5*bases+i*bases] for i in range(4)]
        sequence=raw[base_offset+8*bases:base_offset+9*bases].decode('ascii').upper()
        quality=[prob['ACGT'.index(c)][i] if c in 'ACGT' else 0 for i,c in enumerate(sequence)]
    else:
        channels={b:values[i::4] for i,b in enumerate('ACGT')};peaks=[];quality=[];letters=[]
        for i in range(bases):
            position=base_offset+i*12;peaks.append(struct.unpack_from('>I',raw,position)[0]);c=chr(raw[position+8]).upper();letters.append(c);quality.append(raw[position+4+'ACGT'.index(c)] if c in 'ACGT' else 0)
        sequence=''.join(letters)
    # SCF confidence bytes are supplied confidence values, not newly called peaks.
    confidence=quality
    return Chromatogram(Path(path).stem,sequence,peaks,[],channels,source='SCF '+version.decode('ascii','replace'),metadata=dict(imported_confidence_bytes=confidence,confidence_note='Original SCF confidence bytes are retained; their scale is not assumed to be Phred. Coordinates refer to the original imported calls.'))
