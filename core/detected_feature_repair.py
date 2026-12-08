"""Explicit review of historical exact detections with reversed origin-part order.

No silent migration: proposals require exact current-template DNA and frame evidence;
only a later guarded, undoable Apply changes the selected feature part ordering.
"""
from dataclasses import dataclass
from hashlib import sha256
from weakref import ref
from core.compatibility import content_fingerprint
from core.primers import reverse_complement
from core.features import Feature
from core.sequence import Sequence
from smart_tools.translation_exceptions import translated_codons


@dataclass(frozen=True)
class CodingOrderRepair:
    feature_index:int
    name:str
    template_name:str
    before_parts:tuple
    after_parts:tuple
    protein_before:str
    protein_after:str
    coding_bases:int
    template_sha256:str


@dataclass(frozen=True)
class CodingOrderReview:
    source_ref:object
    fingerprint:str
    source_name:str
    source_length:int
    proposals:tuple
    omitted:tuple
    features_scanned:int
    feature_refs:tuple


def _first(q,key,default=None):
    value=q.get(key,default)
    return value[0] if isinstance(value,(list,tuple)) and value else None if isinstance(value,(list,tuple)) else value


def _frame(q,key,default):
    value=_first(q,key,default)
    if type(value) not in (str,int):raise ValueError('Unsupported translation frame metadata.')
    if isinstance(value,str) and not value.strip().isdigit():raise ValueError('Unsupported translation frame metadata.')
    return int(value)


def review_coding_orders(sequence,library):
    if sequence is None:raise ValueError('Open a DNA document to review detected features.')
    if len(sequence)>200_000 or len(sequence.features)>5000:raise ValueError('Coding-order review supports up to 200,000 reference bases and 5,000 features.')
    proposals=[];omitted=[];n=len(sequence)
    for index,feature in enumerate(sequence.features):
        parts=feature.parts
        # Only the historical negative-strand tail/head layout is considered.
        if feature.strand!=-1 or len(parts)!=2:continue
        if any(len(p)!=2 or any(type(v) is not int for v in p) for p in parts):continue
        (a,end),(zero,b)=parts
        if end!=n or zero!=0 or not 0<b<=a<n:continue
        def skip(reason):omitted.append((index,feature.name or feature.type,reason))
        if not sequence.is_circular:skip('Circular topology is required; linear DNA ends are not inferred to be joined.');continue
        if b==a:skip('Whole-reference boundary order is ambiguous; review it manually.');continue
        q=feature.qualifiers
        if feature.type.strip().upper() not in ('CDS','MAT_PEPTIDE','SIG_PEPTIDE','TRANSIT_PEPTIDE') and not q.get('translation'):
            skip('This annotation has no explicit coding/translation evidence.');continue
        if q.get('gge_translation_review') or any(key in q for key in ('transl_except','anticodon','rpt_unit_range','tag_peptide','ribosomal_slippage')) or q.get('exception'):
            skip('An existing review marker or programmed/positional translation annotation requires separate review.');continue
        try:
            scores=(_first(q,'gge_match_identity',''),_first(q,'gge_match_coverage',''))
            exact=_first(q,'gge_match_method') in ('exact_dna','local_dna_alignment') and not any(isinstance(v,bool) for v in scores) and all(float(v)==1 for v in scores)
        except (ValueError,TypeError):exact=False
        name=_first(q,'gge_match_template_name');kind=_first(q,'gge_match_template_type')
        if not exact or not isinstance(name,str) or kind!=feature.type:
            skip('Exact full-coverage detected-template provenance is missing or changed.');continue
        after=tuple(tuple(p) for p in parts[::-1]);dna=''.join(reverse_complement(sequence.seq[lo:hi]) for lo,hi in after)
        if set(dna)-set('ACGT'):skip('Ambiguous coding DNA cannot establish an exact repair.');continue
        matches=[t for t in library.templates if t['name']==name and t['type']==kind and t['sequence']==dna]
        if len(matches)!=1:skip('The loaded library does not contain one uniquely matching exact template.');continue
        template=matches[0]
        try:
            if any(_frame(q,key,default)!=_frame(template['qualifiers'],key,default) for key,default in [('codon_start',1),('transl_table',1)]):
                raise ValueError('Current and template translation frame/genetic code differ.')
            proposed=feature.copy(parts=[list(p) for p in after])
            before_records=translated_codons(sequence,feature);after_records=translated_codons(sequence,proposed)
            expected_sequence=Sequence(seq=dna,topology='linear')
            expected_feature=Feature(type=kind,start=0,end=len(dna),strand=1,qualifiers=template['qualifiers'])
            expected=translated_codons(expected_sequence,expected_feature)
            protein_before=''.join(aa for aa,positions in before_records);protein_after=''.join(aa for aa,positions in after_records)
            if protein_after!=''.join(aa for aa,positions in expected):raise ValueError('Proposed computed protein does not match the template frame.')
            # Validate every codon position, even when repetitive DNA gives an
            # unchanged amino-acid string before and after the order correction.
            coding_positions=tuple(p for lo,hi in after for p in range(hi-1,lo-1,-1));offset=_frame(q,'codon_start',1)-1
            expected_positions=tuple(coding_positions[i:i+3] for i in range(offset,len(coding_positions)-2,3))
            if tuple(positions for aa,positions in after_records)!=expected_positions:raise ValueError('Proposed coding-base order could not be verified.')
        except (ValueError,TypeError,IndexError) as error:skip(str(error));continue
        proposals.append(CodingOrderRepair(index,feature.name or feature.type,name,tuple(tuple(p) for p in parts),after,protein_before,protein_after,len(dna),sha256(dna.encode('ascii')).hexdigest()))
    return CodingOrderReview(ref(sequence),content_fingerprint(sequence),sequence.name,n,tuple(proposals),tuple(omitted),len(sequence.features),tuple((p.feature_index,ref(sequence.features[p.feature_index])) for p in proposals))


def apply_coding_orders(core,review,proposal_rows):
    sequence=core.sequence
    if sequence is None or review.source_ref() is not sequence or content_fingerprint(sequence)!=review.fingerprint:
        raise ValueError('The reviewed document changed. Close and reopen the coding-order review before applying.')
    rows=list(proposal_rows)
    if not rows or any(type(i) is not int or not 0<=i<len(review.proposals) for i in rows):raise ValueError('Choose valid checked repair proposals.')
    selected=[review.proposals[i] for i in sorted(set(rows))]
    identities=dict(review.feature_refs)
    for proposal in selected:
        if identities[proposal.feature_index]() is not sequence.features[proposal.feature_index] or tuple(tuple(p) for p in sequence.features[proposal.feature_index].parts)!=proposal.before_parts:
            raise ValueError('A reviewed feature changed. Reopen the coding-order review.')
    prepared=[(p.feature_index,[list(part) for part in p.after_parts]) for p in selected]
    from core.commands import DocumentCommand
    def correct(target):
        for index,parts in prepared:target.features[index].parts=[part.copy() for part in parts]
    core.do(DocumentCommand('feature',f'Correct coding order of {len(selected)} detected origin feature'+('s' if len(selected)!=1 else ''),correct))
    return len(selected)
