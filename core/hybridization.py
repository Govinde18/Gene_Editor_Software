"""Bounded primer hybridization with 3′ anchors and optional display-only sites."""
from functools import lru_cache
import re
from .primers import Primer,reverse_complement


@lru_cache(maxsize=64)
def binding_sites(template,primer,circular,min_match=12,min_tm=0.0,allow_mismatch=False,show_5prime=False,min_5prime=15):
    from primer_design.tm_calculator import tm_nearest_neighbor
    if not 1<=min_match<=100 or not 1<=min_5prime<=100 or (min_tm is not None and not -50<=min_tm<=100):raise ValueError("Invalid hybridization parameters")
    if len(template)>2_000_000:raise ValueError("Primer hybridization supports up to 2 million bases")
    n=len(template);primer=primer.upper();template=template.upper()
    if n==0 or len(primer)<min_match or set(primer)-set("ACGT"):return ()
    max_length=min(n,len(primer));hits=[];seen=set();candidates=0
    if len(primer)>500:raise ValueError("Hybridization supports primers up to 500 bases")
    for strand,text in ((1,template),(-1,reverse_complement(template))):
        search=text+(text[:max_length-1] if circular else "")
        def segment(left,length):return "".join(text[(left+i)%n] for i in range(length))
        for anchored,minimum in ((True,min_match),(False,min_5prime)):
            if (not anchored and not show_5prime) or max_length<minimum:continue
            seed=primer[-minimum:] if anchored else primer[:minimum]
            patterns=[seed]
            if allow_mismatch:
                indices=range(len(seed)-1) if anchored else range(1,len(seed))
                patterns.extend(seed[:i]+"[ACGT]"+seed[i+1:] for i in indices)
            pattern="(?=(?:"+"|".join(patterns)+"))"
            for match in re.finditer(pattern,search):
                candidates+=1
                if candidates>5000:raise ValueError("Too many candidate primer sites; increase the match requirement")
                seed_start=match.start();seed_end=seed_start+minimum;best=None
                for length in range(minimum,max_length+1):
                    left=seed_end-length if anchored else seed_start
                    if not circular and (left<0 or left+length>n):break
                    observed=segment(left,length);oligo=primer[-length:] if anchored else primer[:length]
                    mismatches=[i for i,(a,b) in enumerate(zip(oligo,observed)) if a!=b]
                    if len(mismatches)>int(allow_mismatch) or set(observed)-set("ACGT"):break
                    if mismatches and (mismatches[0]==0 or mismatches[0]==length-1):continue
                    best=(left,length,oligo,observed,len(mismatches))
                if best is None:continue
                left,length,oligo,observed,mismatches=best
                if not anchored and length==len(primer):continue
                start=(left if strand==1 else n-left-length)%n if circular else (left if strand==1 else n-left-length)
                if not 0<=start<n:continue
                end=start+length;key=(start,end,strand,anchored)
                if key in seen:continue
                seen.add(key)
                try:
                    if not mismatches:tm=tm_nearest_neighbor(oligo)
                    else:
                        from Bio.SeqUtils import MeltingTemp as mt
                        from .sequence import COMPLEMENT
                        tm=round(mt.Tm_NN(oligo,c_seq=observed.translate(COMPLEMENT),
                            nn_table=mt.DNA_NN3,imm_table=mt.DNA_IMM1,strict=True,
                            dnac1=250,dnac2=250,Na=50,Mg=1.5,dNTPs=0.2,saltcorr=7),1)
                except ValueError:tm=None
                if min_tm is not None and ((tm is None and min_tm!=0) or (tm is not None and tm<min_tm)):continue
                hits.append((start,end,strand,length,tm,"3prime" if anchored else "5prime",mismatches))
                if len(hits)>=1000:raise ValueError("More than 1,000 primer sites; increase the match requirement")
    return tuple(sorted(hits,key=lambda hit:(hit[0],-hit[2])))


def display_primers(sequence,split=False):
    if not sequence.hybridization.get("enabled",False):result=sequence.primers
    else:result=_hybridized_primers(sequence)
    if not split:return result
    parts=[];n=len(sequence)
    for primer in result:
        if primer.is_bound and n and primer.end>n:
            for a,b in ((primer.start,n),(0,primer.end-n)):
                if b>a:
                    part=Primer.from_dict(primer.to_dict());part.start=a;part.end=b
                    part._original=getattr(primer,'_original',primer)
                    part._binding_range=getattr(primer,'_binding_range',(primer.start,primer.end))
                    for key in ('_annealed_length','_hybridization_tm','_hybridization_kind','_hybridization_mismatches'):
                        if hasattr(primer,key):setattr(part,key,getattr(primer,key))
                    parts.append(part)
        else:parts.append(primer)
    return parts


def _hybridized_primers(sequence):
    result=[]
    options=sequence.hybridization
    for primer in sequence.primers:
        if not primer.visible:continue
        for start,end,strand,length,tm,kind,mismatches in binding_sites(sequence.seq,primer.sequence,
                sequence.is_circular,options.get("min_match",12),options.get("min_tm",0.0),
                options.get("allow_mismatch",False),options.get("show_5prime",False),options.get("min_5prime",15)):
            bound=Primer.from_dict(primer.to_dict());bound.start=start;bound.end=end;bound.strand=strand
            bound._original=primer;bound._binding_range=(start,end)
            bound._annealed_length=length;bound._hybridization_tm=tm
            bound._hybridization_kind=kind;bound._hybridization_mismatches=mismatches
            if kind=="5prime":bound.name+=" (5′ only)"
            result.append(bound)
    return result


def relocate_primer(sequence,primer):
    options=sequence.hybridization
    hits=binding_sites(sequence.seq,primer.sequence,sequence.is_circular,
        options.get("min_match",12),options.get("min_tm",0),options.get("allow_mismatch",False))
    if hits:primer.start,primer.end,primer.strand=hits[0][:3];return True
    primer.start=primer.end=-1;return False
