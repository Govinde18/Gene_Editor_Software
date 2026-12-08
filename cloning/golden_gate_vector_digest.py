"""Isolated prototype: retain a circular vector's enzyme-free Type IIS arc."""
from dataclasses import dataclass
import re
from core.sequence import Sequence
from core.cloning_annotations import transfer_segments
from core.primers import reverse_complement
from cloning.golden_gate import GoldenGateAssembly
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES


@dataclass
class VectorDigest:
    source: Sequence
    backbone: Sequence
    source_representation: str
    overhang_left: str
    overhang_right: str
    retained_ranges: list
    original_origin: int
    counts: dict
    warnings: list


def digest_vector(source,enzyme='BsaI'):
    if source.file_metadata.get('strandedness')=='single':raise ValueError('Golden Gate vector digestion requires double-stranded DNA.')
    if not source.is_circular:raise ValueError('Automatic vector-backbone retention requires a circular source.')
    if not 80<=len(source)<=200_000 or set(source.seq)-set('ACGT'):raise ValueError('Use 80–200,000 unambiguous vector bases.')
    if enzyme not in GOLDEN_GATE_ENZYMES:raise ValueError('Choose a supported Type IIS enzyme.')
    info=GOLDEN_GATE_ENZYMES[enzyme];pattern=info['pattern'];n=len(source)
    searchable=source.seq+source.seq[:len(pattern)-1]
    forward=[m.start() for m in re.finditer('(?='+pattern+')',searchable) if m.start()<n]
    reverse=[m.start() for m in re.finditer('(?='+reverse_complement(pattern)+')',searchable) if m.start()<n]
    if len(forward)!=1 or len(reverse)!=1:raise ValueError('Choose a vector with exactly one forward and one reverse Type IIS site, or prepare the backbone explicitly.')
    from core.chemistry import site_status
    status,note=site_status(enzyme,source.chemistry)
    if status=='blocked':raise ValueError(note)
    warnings=[note] if status=='unknown' else []
    # Rotating the source supplies a linear coordinate representation for the
    # existing cut-site engine. It is not a PCR product or invented preparation.
    rotation=forward[0];representation=source.seq[rotation:]+source.seq[:rotation]
    fragment,issues=GoldenGateAssembly(enzyme).process_fragment(source.name,representation)
    if issues:raise ValueError('Circular Type IIS geometry requires explicit preparation: '+'; '.join(issues))
    if len(fragment.insert)<48:raise ValueError('Retain at least 48 bases of vector backbone.')
    first=next(site.position for site in fragment.cut_sites if site.strand==1)
    last=next(site.position for site in fragment.cut_sites if site.strand==-1)
    start=(rotation+first)%n;stop=(rotation+last)%n
    ranges=[(start,stop)] if start<stop else [(start,n),(0,stop)]
    ranges=[(a,b) for a,b in ranges if a<b]
    literal=''.join(source.seq[a:b] for a,b in ranges)
    if literal!=fragment.insert:raise ValueError('Circular vector cut coordinates failed the retained-DNA check.')
    backbone=Sequence(name=source.name,seq=literal,topology='linear')
    segments=[];offset=0;origin=0
    for a,b in ranges:
        segments.append((a,b,offset,1))
        if a==0:origin=offset
        offset+=b-a
    counts=transfer_segments(source,backbone,segments,report_outside=True)
    backbone.file_metadata['golden_gate_digest']=dict(enzyme=enzyme,left_overhang=fragment.overhang_5p,right_overhang=fragment.overhang_3p,retained_ranges=ranges)
    from core.chemistry import default_chemistry
    backbone.chemistry=default_chemistry()
    for key in ('dam','dcm','cpg'):backbone.chemistry[key]=source.chemistry.get(key,'unknown')
    backbone.chemistry.update(left_phosphate='yes',right_phosphate='yes')
    # Golden Gate digest.seq is a consensus reference including both fusion
    # overhang windows. Keep end-type fields unknown rather than presenting it
    # as a double-stranded core with separately appended physical end bases.
    backbone.file_metadata['golden_gate_digest']['sequence_convention']='Consensus reference includes both overhang windows; not a separately trimmed double-stranded core.'
    backbone.comments=f'Existing {enzyme} vector digestion. {counts["omitted"]} removed/interrupted source annotations omitted. No PCR is simulated.'
    return VectorDigest(source.clone(),backbone,representation,fragment.overhang_5p,fragment.overhang_3p,ranges,origin,counts,warnings)
