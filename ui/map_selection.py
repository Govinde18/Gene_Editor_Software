"""Reference-coordinate range helpers for map gestures; no sequence edits."""
def circular_ranges(anchor,travel,length):
    size=min(length,abs(travel))
    if size==0:return []
    if size==length:return [(0,length)]
    start=(anchor if travel>0 else anchor+travel)%length;end=start+size
    return [(start,end)] if end<=length else [(start,length),(0,end-length)]


def spanning_ranges(parts,length,circular):
    ranges=sorted((a,b) for a,b in parts if 0<=a<=b<=length)
    if not ranges:return []
    merged=[]
    for a,b in ranges:
        if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else:merged.append((a,b))
    if not circular:return [(merged[0][0],merged[-1][1])] if merged[0][0]<merged[-1][1] else []
    gaps=[(merged[(i+1)%len(merged)][0]+(length if i==len(merged)-1 else 0)-b,i) for i,(a,b) in enumerate(merged)]
    gap,index=max(gaps)
    if gap<=0:return [(0,length)]
    start=merged[(index+1)%len(merged)][0]
    return circular_ranges(start,length-gap,length)
