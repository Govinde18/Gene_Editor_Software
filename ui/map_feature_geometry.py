"""Transient map arcs; stored compound/coding locations remain untouched."""

def original_feature(feature):
    return getattr(feature,'_original',feature)


def _wrapped_arc(feature,length):
    parts=feature.parts
    q=feature.qualifiers
    if len(parts)<2 or feature.strand not in (-1,1) or 'ribosomal_slippage' in q or 'ribosomal slippage' in str(q.get('exception','')).lower() or q.get('gge_translation_review'):
        return None
    if any(len(p)!=2 or any(type(v) is not int for v in p) or not 0<=p[0]<p[1]<=length for p in parts):return None
    ordered=sorted(parts,key=lambda p:(p[0],p[1]))
    if any(b>c for (a,b),(c,d) in zip(ordered,ordered[1:])):return None
    wraps=False
    for (a,b),(c,d) in zip(parts,parts[1:]):
        if feature.strand>0:
            if b%length!=c:return None
            wraps|=b==length and c==0
        else:
            if (a-1)%length!=d-1:return None
            wraps|=a==0 and d==length
    if not wraps:return None
    start,end=(parts[0][0],parts[-1][1]) if feature.strand>0 else (parts[-1][0],parts[0][1])
    if sum(b-a for a,b in parts)!=((end-start)%length or length):return None
    return start,end


def map_features(sequence,circular=False):
    """Return drawable arcs, joining only an intact, correctly ordered origin arc."""
    if sequence is None:return []
    result=[];n=len(sequence)
    for feature in sequence.features:
        if not feature.parts and feature.start==feature.end:continue
        arc=_wrapped_arc(feature,n) if n and circular and sequence.is_circular else None
        if arc is not None:
            proxy=feature.copy(start=arc[0],end=arc[1],parts=[]);proxy._original=feature;result.append(proxy)
        elif feature.parts or (sequence.is_circular and feature.start>feature.end and not circular):
            parts=feature.parts or [[feature.start,n],[0,feature.end]]
            for a,b in parts:
                if b<=a:continue
                proxy=feature.copy(start=a,end=b,parts=[]);proxy._original=feature;result.append(proxy)
        else:result.append(feature)
    return result
