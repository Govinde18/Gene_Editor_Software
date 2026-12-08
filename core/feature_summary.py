"""Bounded read-only evidence for feature locations, sequence and translations."""
from core.sequence import COMPLEMENT

MAX_SUMMARY_BASES=250_000

def feature_regions(sequence,feature):
    n=len(sequence)
    if feature.parts:
        if len(feature.parts)>10_000:raise ValueError('Too many joined feature segments')
        if any(not isinstance(part,(list,tuple)) for part in feature.parts):raise ValueError('Invalid joined feature segment')
        regions=[tuple(part) for part in feature.parts]
    elif sequence.is_circular and (feature.start>feature.end or feature.end>n):
        if not 0<=feature.start<n or feature.end<0 or (feature.end>n and not 0<feature.end-feature.start<=n):
            raise ValueError('Invalid circular feature location')
        stop=feature.end-n if feature.end>n else feature.end
        regions=[(a,b) for a,b in [(feature.start,n),(0,stop)] if a<b]
    else:regions=[(feature.start,feature.end)]
    if any(len(part)!=2 or any(type(v) is not int for v in part) or not 0<=part[0]<part[1]<=n for part in regions):
        raise ValueError('Feature location is outside the reference DNA')
    return regions

def feature_summary(sequence,feature):
    regions=feature_regions(sequence,feature);length=sum(b-a for a,b in regions)
    ordered=regions if feature.parts or feature.strand!=-1 else list(reversed(regions))
    preview=''
    for a,b in ordered:
        need=42-len(preview)
        if not need:break
        chunk=sequence.seq[max(a,b-need):b].translate(COMPLEMENT)[::-1] if feature.strand==-1 else sequence.seq[a:min(b,a+need)]
        preview+=chunk
    gc=None
    if length<=MAX_SUMMARY_BASES:
        gc=100*sum(sequence.seq[a:b].upper().count('G')+sequence.seq[a:b].upper().count('C') for a,b in regions)/length
    result=dict(regions=regions,region_text=', '.join(f'{a+1:,}–{b:,}' for a,b in regions),length=length,gc=gc,preview=preview,preview_truncated=length>42,amino_symbols=None,stop_codons=None,translation_review='',translation='')
    translated=feature.type.strip().upper() in {'CDS','MAT_PEPTIDE','SIG_PEPTIDE','TRANSIT_PEPTIDE'} or bool(feature.qualifiers.get('translation'))
    if translated:
        try:
            if length>MAX_SUMMARY_BASES:raise ValueError('Translation exceeds the compact-summary size limit')
            if not feature.parts and feature.strand==-1 and sequence.is_circular and (feature.start>feature.end or feature.end>len(sequence)):
                raise ValueError('Reverse-origin coding order requires explicit joined segments')
            from smart_tools.translation_exceptions import translated_codons
            candidate=feature.copy(parts=[list(part) for part in regions]) if not feature.parts and feature.end>len(sequence) else feature
            records=translated_codons(sequence,candidate)
            result['translation']=''.join(aa for aa,_ in records)
            result['amino_symbols']=sum(aa!='*' for aa,_ in records)
            result['stop_codons']=sum(aa=='*' for aa,_ in records)
        except (ValueError,TypeError,IndexError) as error:result['translation_review']=str(error)
    return result
