"""A single cloning arc in reference coordinates, optionally across an origin."""
def region_intervals(length,start,end,circular=False):
    """Convert inclusive one-based controls to ordered half-open source spans."""
    if not all(type(x) is int for x in (length,start,end)) or not 1<=start<=length or not 1<=end<=length:
        raise ValueError('Fragment region must be within the source DNA.')
    if start<=end:return [(start-1,end)]
    if not circular:raise ValueError('A region crossing the origin requires an unchanged circular source. Reload the circular document or choose start before end.')
    return [(start-1,length),(0,end)]

def region_dna(text,start,end,circular=False,reverse=False):
    from .primers import reverse_complement
    dna=''.join(text[a:b] for a,b in region_intervals(len(text),start,end,circular))
    return reverse_complement(dna) if reverse else dna

def region_mapping(length,start,end,circular=False,reverse=False):
    intervals=region_intervals(length,start,end,circular);size=sum(b-a for a,b in intervals);offset=0;segments=[]
    for a,b in intervals:
        segments.append((a,b,size-offset-(b-a) if reverse else offset,-1 if reverse else 1));offset+=b-a
    return segments

def selection_arc(parts,length,circular=False):
    """Return one forward reference arc; never fill gaps in a compound selection."""
    if not parts or any(not 0<=a<b<=length for a,b in parts):return None
    merged=[]
    for a,b in sorted(parts):
        if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else:merged.append((a,b))
    if len(merged)==1:return merged[0]
    if circular and len(merged)==2 and merged[0][0]==0 and merged[1][1]==length:
        return merged[1][0],merged[0][1]
    return None
