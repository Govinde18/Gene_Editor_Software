"""Verified exact local translation-coordinate transfer through retained cloning DNA.

INSDC feature-table reference: https://www.insdc.org/submitting-standards/feature-table/
Unstructured notes and unsupported positional qualifiers are never rewritten here.
"""
from itertools import zip_longest
from core.sequence import COMPLEMENT
from smart_tools.translation_exceptions import parse_exceptions,exact_codon_positions,translated_codons

GENERATED_REVIEW='Cloning changed annotation coordinates; review positional qualifiers before translation.'
UNSUPPORTED_POSITIONAL={'anticodon','rpt_unit_range','tag_peptide'}
MAX_CODING_BASES=250_000


def ordered_codon_location(positions,strand,length,circular=False):
    """Serialize exact coding-order positions and require an identical parse round-trip."""
    if strand not in (-1,1) or len(positions)!=3 or any(type(p) is not int or not 0<=p<length for p in positions):
        raise ValueError('Three exact local coding-order positions are required')
    groups=[]
    for p in positions:
        if groups and p==groups[-1][-1]+strand:groups[-1].append(p)
        else:groups.append([p])
    pieces=[]
    for group in groups:
        a,b=min(group)+1,max(group)+1;text=str(a) if a==b else f'{a}..{b}'
        pieces.append(text if strand==1 else f'complement({text})')
    text=pieces[0] if len(pieces)==1 else 'join('+','.join(pieces)+')'
    if exact_codon_positions(text,length,strand,circular)!=tuple(positions):raise ValueError('Exception location round-trip changed coding order')
    return text


def _coding_positions(feature,length,circular):
    parts=feature.parts or ([[feature.start,length],[0,feature.end]] if circular and feature.start>feature.end else [[feature.start,feature.end]])
    for a,b in parts:
        if not 0<=a<b<=length:raise ValueError('Invalid coding feature coordinates')
        yield from range(a,b) if feature.strand==1 else range(b-1,a-1,-1)


def _check_coding_size(feature,length,circular):
    parts=feature.parts or ([[feature.start,length],[0,feature.end]] if circular and feature.start>feature.end else [[feature.start,feature.end]])
    total=0
    for a,b in parts:
        if type(a) is not int or type(b) is not int or not 0<=a<b<=length:raise ValueError('Invalid coding feature coordinates')
        total+=b-a
        if total>MAX_CODING_BASES:raise ValueError(f'Automatic coding-coordinate transfer is limited to {MAX_CODING_BASES:,} coding bases per feature')


def remap_coding_qualifiers(source,target,feature,mapped,segments,*,context='cloning'):
    """Return a verified copy plus review text; leave both input records untouched.

    Caller supplies the same DNA-verified source intervals used for annotation
    transfer. Every coding base, including incomplete terminal bases, is checked
    again here along with coding-order codons and their computed amino acids.
    """
    if context not in ('cloning','DNA orientation'):raise ValueError('Unsupported coordinate-transfer context')
    if feature.qualifiers.get('gge_translation_review'):raise ValueError('An existing translation review marker requires explicit review')
    if mapped.qualifiers.get('gge_translation_review') not in (None,'',GENERATED_REVIEW):raise ValueError('Unsupported translation review condition')
    if UNSUPPORTED_POSITIONAL.intersection(feature.qualifiers):raise ValueError('Unsupported positional qualifier requires review')
    if feature.strand not in (-1,1) or mapped.strand not in (-1,1):raise ValueError('A defined coding strand is required')
    if source.is_circular and feature.strand<0 and feature.start>feature.end and not feature.parts:raise ValueError('Implicit reverse-origin coding order requires review')
    for a,b,destination,direction in segments:
        if any(type(v) is not int for v in (a,b,destination,direction)) or not 0<=a<b<=len(source) or direction not in (-1,1):raise ValueError('Invalid retained-DNA mapping')
    _check_coding_size(feature,len(source),source.is_circular);_check_coding_size(mapped,len(target),target.is_circular)
    original=translated_codons(source,feature)
    entries=parse_exceptions(feature,len(source),source.is_circular)
    def position(p):
        matches=[destination+(p-a if direction==1 else b-1-p) for a,b,destination,direction in segments if a<=p<b]
        if len(matches)!=1:raise ValueError('A coding base is not uniquely retained')
        result=matches[0]%len(target) if target.is_circular else matches[0]
        if not 0<=result<len(target):raise ValueError('Mapped coding base is outside the product')
        return result
    for old,new in zip_longest(_coding_positions(feature,len(source),source.is_circular),_coding_positions(mapped,len(target),target.is_circular)):
        if old is None or new is None or position(old)!=new:raise ValueError('Coding base order or length changed')
        old_base=source.seq[old].upper();new_base=target.seq[new].upper()
        if feature.strand<0:old_base=old_base.translate(COMPLEMENT)
        if mapped.strand<0:new_base=new_base.translate(COMPLEMENT)
        if old_base!=new_base:raise ValueError('Coding DNA changed')
    rewritten=[];notes=[]
    for entry in entries:
        new=tuple(position(p) for p in entry.positions)
        location=ordered_codon_location(new,mapped.strand,len(target),target.is_circular)
        rewritten.append(f'(pos:{location},aa:{entry.amino_name})')
        notes.append(f'{entry.location} -> {location} ({entry.amino_name})')
    candidate=mapped.copy();candidate.qualifiers.pop('gge_translation_review',None)
    if rewritten:candidate.qualifiers['transl_except']=rewritten[0] if isinstance(feature.qualifiers['transl_except'],str) else rewritten
    observed=translated_codons(target,candidate)
    if len(original)!=len(observed):raise ValueError('Translated coding length changed')
    for (old_aa,old_positions),(new_aa,new_positions) in zip(original,observed):
        if old_aa!=new_aa or tuple(position(p) for p in old_positions)!=new_positions:raise ValueError('Coding codons or amino-acid sequence changed')
    details='; '.join(notes) if notes else 'explicit joined coding-segment order retained'
    # Retain bounded, readable provenance in ordinary native/GenBank qualifiers.
    prior=candidate.qualifiers.get('gge_coding_remap',[])
    if isinstance(prior,str):prior=[prior]
    if not isinstance(prior,list):prior=[]
    record=f'Verified {context} coordinate transfer. Coding DNA, codon order and computed amino acids unchanged. Locations: '+details
    if len(record)>5000:record=record[:4950]+' [additional location details omitted]'
    candidate.qualifiers['gge_coding_remap']=[str(x)[:5000] for x in prior[-7:]]+[record]
    return candidate,record
