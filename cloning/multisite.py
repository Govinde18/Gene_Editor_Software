"""Reviewed annotated-site LR chain; actual sequence overlap defines each crossover."""
import re
from difflib import SequenceMatcher
from core.sequence import Sequence
from core.features import Feature


def sites(document):
    return [f for f in document.features if re.fullmatch(r'att[LR][1-9][0-9]*r?',f.label.replace(' ',''),re.I) and not f.parts and 0<=f.start<f.end<=len(document)]


def _site(document,label):
    found=[f for f in sites(document) if f.label.casefold()==label.casefold()]
    if len(found)!=1:raise ValueError(document.name+': select one unambiguous contiguous annotated '+label)
    return found[0]


def _boundary(left,lf,right,rf):
    if lf.strand!=rf.strand:raise ValueError('Partner sites face opposite directions; orient source documents before planning the LR chain')
    a=re.fullmatch(r'att([LR])(\d+)(r?)',lf.label.replace(' ',''),re.I);b=re.fullmatch(r'att([LR])(\d+)(r?)',rf.label.replace(' ',''),re.I)
    if not a or not b or a[2]!=b[2] or {a[1].upper(),b[1].upper()}!={'L','R'}:raise ValueError('Each junction must pair attL and attR sites of the same numbered family')
    lseq=left.seq[lf.start:lf.end];rseq=right.seq[rf.start:rf.end]
    if max(len(lseq),len(rseq))>2000:raise ValueError('Annotate attachment sites up to 2,000 bp, not the entire recombination cassette')
    def declared(feature):
        value=feature.qualifiers.get('gateway_core')
        if isinstance(value,list):value=value[0] if len(value)==1 else None
        return value.upper() if isinstance(value,str) else value
    left_core,right_core=declared(lf),declared(rf)
    if left_core and right_core and left_core!=right_core:raise ValueError('Partner gateway_core qualifiers disagree; review both source sites')
    explicit=left_core or right_core
    if isinstance(explicit,list):explicit=explicit[0]
    if explicit:
        motif=explicit.upper()
        if len(motif)<7 or lseq.count(motif)!=1 or rseq.count(motif)!=1:raise ValueError('Declared gateway_core must occur once in both annotated sites')
        x,y=lseq.index(motif),rseq.index(motif)
    else:
        blocks=[v for v in SequenceMatcher(None,lseq,rseq,autojunk=False).get_matching_blocks() if v.size>=7]
        if not blocks:raise ValueError('Partner sites have no supported shared crossover sequence; review orientation or declare gateway_core')
        size=max(v.size for v in blocks);longest=[v for v in blocks if v.size==size]
        products={lseq[:v.a]+rseq[v.b:] for v in longest}
        if len(products)>1:raise ValueError('Ambiguous shared site sequence; add a reviewed gateway_core qualifier to the sites')
        x,y=longest[0].a,longest[0].b
    return dict(left_cut=lf.start+x,right_cut=rf.start+y,left=lf,right=rf,number=a[2],label='attB'+a[2])


def plan_multisite(vector,entries,vector_sites,entry_sites):
    if not vector.is_circular or not 2<=len(entries)<=4 or len(entry_sites)!=len(entries) or len(vector_sites)!=2:raise ValueError('Use a circular destination vector and 2–4 ordered entry clones with selected flank sites')
    documents=[vector]+list(entries)
    if any(d.file_metadata.get('strandedness')=='single' for d in documents):raise ValueError('MultiSite Gateway requires double-stranded DNA sources.')
    if sum(len(d) for d in documents)>200000 or any(set(d.seq)-set('ACGT') for d in documents):raise ValueError('Use unambiguous annotated DNA totaling at most 200 kb')
    vleft,vright=[_site(vector,label) for label in vector_sites]
    flank_pairs=[[_site(d,label) for label in pair] for d,pair in zip(entries,entry_sites)]
    if any(len(pair)!=2 for pair in flank_pairs) or any(pair[0].end>pair[1].start for pair in flank_pairs) or vleft.end>vright.start:raise ValueError('Flank sites must be nonoverlapping and ordered left to right; rotate or reverse sources first')
    boundaries=[_boundary(vector,vleft,entries[0],flank_pairs[0][0])]
    for i in range(len(entries)-1):boundaries.append(_boundary(entries[i],flank_pairs[i][1],entries[i+1],flank_pairs[i+1][0]))
    boundaries.append(_boundary(entries[-1],flank_pairs[-1][1],vector,vright))
    blocks=[(vector,0,boundaries[0]['left_cut'])]
    for i,entry in enumerate(entries):
        start,end=boundaries[i]['right_cut'],boundaries[i+1]['left_cut']
        if start>=end:raise ValueError('Crossover boundaries do not enclose an entry payload')
        blocks.append((entry,start,end))
    blocks.append((vector,boundaries[-1]['right_cut'],len(vector)))
    product=Sequence(name=vector.name+'_MultiSite_LR',seq=''.join(d.seq[a:b] for d,a,b in blocks),topology='circular');offset=0;offsets=[]
    for document,a,b in blocks:
        offsets.append(offset)
        for f in document.features:
            if re.fullmatch(r'att[LRPB]\d+r?',f.label.replace(' ',''),re.I):continue
            parts=f.parts or [[f.start,f.end]]
            if all(a<=x<y<=b for x,y in parts):
                mapped=[[x-a+offset,y-a+offset] for x,y in parts];product.features.append(f.copy(start=min(x for x,y in mapped),end=max(y for x,y in mapped),parts=mapped if f.parts else []))
        offset+=b-a
    for i,boundary in enumerate(boundaries):
        junction=offsets[i+1];left_length=boundary['left_cut']-boundary['left'].start;right_length=boundary['right'].end-boundary['right_cut']
        product.features.append(Feature(name=boundary['label'],type='misc_recomb',start=junction-left_length,end=junction+right_length,strand=boundary['left'].strand))
    product.comments='MultiSite LR annotated-site sequence proposal. Partner families and their shared crossover DNA were checked.\n'+'\n'.join(f"{b['left'].label} × {b['right'].label} → {b['label']}" for b in boundaries)+'\nOnly complete source features within retained slices are transferred. Review actual entry/destination maps, hybrid sites, reading frames and kit compatibility. This does not predict reaction yield, host selection or repair.'
    return product,product.comments
