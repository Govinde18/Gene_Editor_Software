"""Explicit INSDC codon overrides and joined-location ribosomal slippage."""
import re
from typing import NamedTuple
from Bio.SeqFeature import Location,ExactPosition
from Bio.Data.IUPACData import protein_letters_3to1_extended
from core.sequence import COMPLEMENT


class TranslationException(NamedTuple):
    location:str
    amino_name:str
    positions:tuple
    amino:str


def exact_codon_positions(text,length,strand,circular=False):
    """Reject nonlocal/oversized ranges before expanding any base positions."""
    location=Location.fromstring(text,length=length,circular=circular)
    if any(p.ref or type(p.start) is not ExactPosition or type(p.end) is not ExactPosition for p in location.parts):
        raise ValueError("Translation exceptions require exact local coordinates")
    # Endpoint comparisons also reject integers too large for Python's len().
    if any(not 0<=int(p.start)<int(p.end)<=length for p in location.parts):
        raise ValueError("Translation exception location is outside the reference DNA")
    if len(location)!=3 or location.strand!=strand:
        raise ValueError("Each exception must identify one codon in its coding strand")
    return tuple(location)


def parse_exceptions(feature,length,circular=False):
    entries=feature.qualifiers.get("transl_except",[])
    if isinstance(entries,str):entries=[entries]
    if not isinstance(entries,list) or len(entries)>50 or any(not isinstance(s,str) or len(s)>1000 for s in entries):
        raise ValueError("Limit explicit translation exceptions to 50 short INSDC expressions")
    result=[];seen=set()
    for text in entries:
        # INSDC qualifiers may be wrapped at any character by a writer. Their
        # layout whitespace is not part of a location or amino-acid token.
        match=re.fullmatch(r"\(pos:(.+),aa:([A-Za-z*]+)\)",''.join(text.split()))
        if not match:raise ValueError("Use INSDC transl_except syntax: (pos:4..6,aa:Sec)")
        positions=exact_codon_positions(match[1],length,feature.strand,circular)
        name=match[2]
        amino={"Sec":"U","Pyl":"O","Ter":"*","TERM":"*","OTHER":"X","*":"*"}.get(name,protein_letters_3to1_extended.get(name.title()))
        if amino is None:raise ValueError(f"Unsupported exception amino acid: {name}")
        if positions in seen:raise ValueError("Conflicting/duplicate translation exception codon")
        seen.add(positions);result.append(TranslationException(match[1],name,positions,amino))
    return result


def exception_map(feature,length,circular=False):
    return {entry.positions:entry.amino for entry in parse_exceptions(feature,length,circular)}


def translated_codons(sequence,feature,table_id=1):
    from smart_tools.genetic_code import genetic_code
    q=feature.qualifiers
    if feature.strand not in (-1,1):raise ValueError("Coding features require a defined forward or reverse strand")
    if q.get("gge_translation_review"):raise ValueError(str(q["gge_translation_review"]))
    value=q.get("transl_table",table_id)
    if isinstance(value,list):value=value[0]
    mapping,starts,_=genetic_code(value)
    slippage="ribosomal_slippage" in q or "ribosomal slippage" in str(q.get("exception","")).lower()
    if slippage and not feature.parts:raise ValueError("Ribosomal slippage requires an explicit ordered joined CDS location")
    parts=feature.parts or ([[feature.start,len(sequence)],[0,feature.end]] if feature.start>feature.end else [[feature.start,feature.end]])
    positions=[]
    for a,b in parts:
        if not 0<=a<b<=len(sequence):raise ValueError("Invalid coding feature coordinates")
        positions.extend(range(a,b) if feature.strand==1 else range(b-1,a-1,-1))
    value=q.get("codon_start","1")
    if isinstance(value,list):value=value[0]
    try:offset=int(value)-1
    except (TypeError,ValueError):raise ValueError("codon_start must be 1, 2 or 3")
    if offset not in (0,1,2):raise ValueError("codon_start must be 1, 2 or 3")
    overrides=exception_map(feature,len(sequence),sequence.is_circular)
    records=[];used=set()
    for i in range(offset,len(positions)-2,3):
        indices=tuple(positions[i:i+3])
        codon=''.join(sequence.seq[p] for p in indices).upper()
        if feature.strand==-1:codon=codon.translate(COMPLEMENT)
        amino="M" if feature.type.upper()=="CDS" and i==0 and offset==0 and codon in starts else mapping.get(codon,"X")
        if indices in overrides:amino=overrides[indices];used.add(indices)
        records.append((amino,indices))
    if used!=set(overrides):raise ValueError("A transl_except location does not match a complete coding-order codon")
    return records
