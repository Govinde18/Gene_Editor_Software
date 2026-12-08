"""Bounded, read-only project search shared by the local analysis worker."""
from pathlib import Path
import hashlib
import os
import re
import stat
from core.sequence import normalize_dna,iupac_to_regex,COMPLEMENT
from core.protein import read_protein,normalize_protein
from core.engine import CoreEngine
from core.sequence_collection import read_collection
from core.primers import sidecar_path,fallback_path

DNA_EXT={".gge",".dna",".gb",".gbk",".genbank",".gbff",".fa",".fasta",".fna",".seq",'.embl','.fastq','.fq'}
PROTEIN_EXT={".faa",".ggp",'.gp','.genpept','.sw','.swiss'}
COLLECTION_EXT={".gb",".gbk",".genbank",".gbff",".fa",".fasta",".fna"}
SKIP_DIRS={".git",".review",".venv","venv","node_modules","__pycache__","build","dist","_internal"}


def _fingerprint(path,limit):
    path=Path(path)
    if not path.exists():return None
    size=path.stat().st_size
    if size>limit:raise ValueError(f"File exceeds {limit//1_000_000} MB: {path.name}")
    return {"size":size,"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}


def project_file_signature(path):
    path=Path(path)
    result={"source":_fingerprint(path,20_000_000)}
    if path.suffix.lower() in DNA_EXT:
        result["sidecar"]=_fingerprint(sidecar_path(str(path)),2_000_000)
        result["cached_primers"]=_fingerprint(fallback_path(str(path)),2_000_000)
    return result


def result_is_current(hit):
    try:
        path=Path(hit["path"])
        if path.is_symlink() or not path.resolve().is_relative_to(Path(hit["root"]).resolve()):return False
        return project_file_signature(path)==hit["signature"]
    except (OSError,ValueError,KeyError):return False


def _ranges(feature,n):
    parts=getattr(feature,"parts",[]) or ([[feature.start,n],[0,feature.end-n]] if feature.end>n else
        [[feature.start,n],[0,feature.end]] if feature.start>feature.end else [[feature.start,feature.end]])
    return [list(part) for part in parts if len(part)==2 and 0<=part[0]<part[1]<=n]


def _dna_hits(sequence,query):
    n=len(sequence)
    if len(query)>n:return
    text=sequence.seq.upper()+(sequence.seq[:len(query)-1].upper() if sequence.is_circular else "")
    reverse=query.translate(COMPLEMENT)[::-1]
    for strand,pattern in [(1,query)]+([(-1,reverse)] if reverse!=query else []):
        for match in re.finditer("(?=("+iupac_to_regex(pattern)+"))",text):
            a=match.start();b=a+len(query)
            if a<n:yield [[a,min(b,n)]]+([[0,b-n]] if b>n else []),strand


def _directory_link(path):
    if path.is_symlink():return True
    tag=getattr(path.lstat(),"st_reparse_tag",0)
    return tag in (getattr(stat,"IO_REPARSE_TAG_SYMLINK",0xA000000C),getattr(stat,"IO_REPARSE_TAG_MOUNT_POINT",0xA0000003))


def search_project(folder,query,mode="dna",recursive=True):
    root=Path(folder).resolve()
    if not root.is_dir():raise ValueError("Choose an existing project folder.")
    if mode not in {"dna","protein","features","primers","documents"}:raise ValueError("Unknown search mode.")
    query=query.strip()
    if mode=="dna":query=normalize_dna(query)
    elif mode=="protein":query=normalize_protein(query)
    if not query or len(query)>500:raise ValueError("Enter a search of 1–500 characters.")
    hits=[];errors=[];skipped=0;files=records_count=visited=entries=total_bytes=total_bases=0
    limit_reason="";stop=False

    def skipped_file(path,error):
        nonlocal skipped
        skipped+=1
        if len(errors)<50:errors.append({"path":str(path),"error":str(error)})

    for directory,dirs,names in os.walk(root,followlinks=False,onerror=lambda error:skipped_file(error.filename,error)):
        visited+=1
        allowed=[]
        for name in sorted(dirs):
            path=Path(directory)/name
            try:
                if name.lower() not in SKIP_DIRS and not _directory_link(path) and path.resolve().is_relative_to(root):allowed.append(name)
            except OSError as error:skipped_file(path,error)
        dirs[:]=allowed if recursive else []
        if visited>1000:limit_reason="1,000 directory limit";break
        for name in sorted(names):
            entries+=1
            if entries>50_000:limit_reason="50,000 directory-entry limit";stop=True;break
            path=Path(directory)/name;extension=path.suffix.lower()
            eligible=PROTEIN_EXT if mode=="protein" else DNA_EXT|PROTEIN_EXT if mode=="documents" else DNA_EXT
            if extension not in eligible:continue
            if files>=500:limit_reason="500 file limit";stop=True;break
            files+=1
            try:
                if path.is_symlink() or not path.resolve().is_relative_to(root):
                    skipped_file(path,"Links outside the selected project are not followed.");continue
                if not path.is_file():continue
                size=path.stat().st_size
                if total_bytes+size>50_000_000:limit_reason="50 MB input-file budget";stop=True;break
                total_bytes+=size
                signature=project_file_signature(path)
                protein=extension in PROTEIN_EXT
                if protein:records=[read_protein(path)]
                elif extension in COLLECTION_EXT:
                    records=read_collection(path)
                    if len(records)==1:
                        engine=CoreEngine();records=[engine.load_file(str(path))]
                else:
                    engine=CoreEngine();records=[engine.load_file(str(path))]
                if project_file_signature(path)!=signature:raise ValueError("File changed while being searched; run the search again.")
                for index,record in enumerate(records):
                    text=record.sequence if protein else record.seq
                    if not protein:
                        normalized=normalize_dna(text)
                        if len(normalized)!=len(text):raise ValueError("Sequence contains embedded whitespace.")
                    if total_bases+len(text)>5_000_000:limit_reason="5,000,000 sequence-symbol budget";stop=True;break
                    total_bases+=len(text);records_count+=1
                    common={"root":str(root),"path":str(path),"record_index":index,"collection":len(records)>1,
                            "record_name":record.name[:500],"kind":"protein" if protein else "dna","length":len(text),"signature":signature,"mode":mode}

                    def append(label,ranges,strand=0,annotation=None):
                        nonlocal stop,limit_reason
                        hits.append(dict(common,label=label[:500],ranges=ranges,strand=strand,annotation=annotation))
                        if len(hits)>=1000:stop=True;limit_reason="1,000 result limit"

                    if mode=="documents":
                        if query.casefold() in record.name.casefold() or query.casefold() in name.casefold():append(record.name,[])
                    elif mode=="dna":
                        for ranges,strand in _dna_hits(record,query):
                            append("DNA pattern",ranges,strand)
                            if stop:break
                    elif mode=="protein":
                        position=0
                        while (position:=text.find(query,position))>=0:
                            append("Protein pattern",[[position,position+len(query)]]);position+=1
                            if stop:break
                    elif mode=="features":
                        for feature_index,feature in enumerate(record.features):
                            if query.casefold() in feature.label.casefold():append(feature.label,_ranges(feature,len(text)),feature.strand,["feature",feature_index])
                            if stop:break
                    else:
                        found=set()
                        for primer_index,primer in enumerate(record.primers):
                            if query.casefold() in primer.name.casefold():
                                ranges=_ranges(primer,len(text)) if primer.is_bound else []
                                found.add((primer.name,tuple(map(tuple,ranges)),primer.strand))
                                append(primer.name,ranges,primer.strand,["primer",primer_index])
                            if stop:break
                        if not stop:
                            for feature_index,feature in enumerate(record.features):
                                if feature.type!="primer_bind" or query.casefold() not in feature.label.casefold():continue
                                ranges=_ranges(feature,len(text));key=(feature.label,tuple(map(tuple,ranges)),feature.strand)
                                if key not in found:append(feature.label,ranges,feature.strand,["feature",feature_index])
                                if stop:break
                    if stop:break
            except (OSError,ValueError,TypeError,KeyError,AttributeError,IndexError) as error:skipped_file(path,error)
            if stop:break
        if stop:break
    return {"root":str(root),"query":query,"mode":mode,"hits":hits,"files":files,"records":records_count,
            "skipped":skipped,"errors":errors,"truncated":bool(limit_reason),"limit_reason":limit_reason,
            "complete":not limit_reason and not skipped}
