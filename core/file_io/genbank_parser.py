"""GenBank import using Biopython, retaining compound locations and qualifiers."""
from io import StringIO
import re
from Bio import SeqIO
from ..sequence import Sequence, normalize_dna
from ..features import Feature

def parse_genbank(filepath):
    with open(filepath, encoding="utf-8-sig") as stream:
        return parse_genbank_text(stream.read())

def parse_genbank_text(text):
    records = list(SeqIO.parse(StringIO(text), "genbank"))
    if len(records) != 1:
        raise ValueError("Open a GenBank file with exactly one sequence record, or use File → Import Multiple Sequences")
    result = sequence_from_record(records[0])
    from core.insdc_metadata import archive_text
    archive_text(result, text)
    return result

def sequence_from_record(record):
    """Convert one record without flattening compound feature locations."""
    result = Sequence(name=record.name, seq=normalize_dna(str(record.seq)),
                      topology=record.annotations.get("topology", "linear"),
                      description=record.description, source=record.annotations.get("source", ""),
                      comments=record.annotations.get("comment", ""))
    if str(record.annotations.get('molecule_type','')).lower()=='ss-dna':result.file_metadata['strandedness']='single'
    for f in record.features:
        if f.location is None: continue
        if any(p.ref for p in f.location.parts):
            raise ValueError("Remote-reference features are not supported; resolve their locations before import")
        parts = [[int(p.start), int(p.end)] for p in f.location.parts]
        qualifiers = {k: v[0] if len(v) == 1 else v for k, v in f.qualifiers.items()}
        # INSDC line wrapping can insert spaces inside an unbroken checksum.
        # Restore only well-formed checksum identifiers, never arbitrary notes.
        if 'source_sha256' in qualifiers:
            value=qualifiers['source_sha256'];values=value if isinstance(value,list) else [value]
            normalized=[]
            for item in values:
                compact=''.join(item.split()) if isinstance(item,str) else item
                normalized.append(compact if isinstance(compact,str) and re.fullmatch(r'[0-9a-fA-F]{64}',compact) else item)
            qualifiers['source_sha256']=normalized if isinstance(value,list) else normalized[0]
        if len({p.strand for p in f.location.parts})>1:
            qualifiers['gge_translation_review']='Mixed-strand source location retained for export; review coding order before translation or sequence proposals.'
        def first(key):
            value = qualifiers.get(key, "")
            return value[0] if isinstance(value, list) else value
        result.features.append(Feature(name=first("label") or first("gene") or first("product") or f.type,
            type=f.type, start=min(a for a, b in parts), end=max(b for a, b in parts),
            strand=f.location.strand or 1, qualifiers=qualifiers,
            notes=first("note"), parts=parts if len(parts)>1 else []))
    from core.insdc_metadata import capture
    capture(record, result)
    return result
