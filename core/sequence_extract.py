"""Create a linear selection document while preserving complete annotations."""
from core.sequence import Sequence
from core.primers import Primer


def extract_selection(source,ranges,name):
    ranges=list(ranges)
    if not ranges:raise ValueError("Select DNA first.")
    for index,(a,b) in enumerate(ranges):
        if not 0<=a<b<=len(source):raise ValueError("Selection is outside the source sequence.")
        if any(a<d and b>c for c,d in ranges[:index]):raise ValueError("Selection segments must not overlap.")
    blocks=[];offset=0
    for a,b in ranges:blocks.append((a,b,offset));offset+=b-a
    def remap(parts):
        mapped=[];covered=0
        for a,b in parts:
            for left,right,offset in blocks:
                lo,hi=max(a,left),min(b,right)
                if lo<hi:mapped.append([offset+lo-left,offset+hi-left]);covered+=hi-lo
        return mapped if covered==sum(b-a for a,b in parts) else []
    result=Sequence(name=name or "Selected DNA",seq="".join(source.seq[a:b] for a,b in ranges),topology="linear",
        description=f"Selected DNA from {source.name}",
        comments="Source regions (1-based): "+", ".join(f"{a+1}–{b}" for a,b in ranges)+
                 ". Only fully contained features and primer binding sites were retained.")
    if source.file_metadata.get('strandedness') in ('single','double'):
        result.file_metadata['strandedness']=source.file_metadata['strandedness']
    for feature in source.features:
        parts=remap(feature.parts or [[feature.start,feature.end]])
        if parts:
            result.features.append(feature.copy(start=min(a for a,b in parts),end=max(b for a,b in parts),
                parts=parts if len(parts)>1 else []))
    for primer in source.primers:
        if not primer.is_bound:continue
        parts=([[primer.start,len(source)],[0,primer.end-len(source)]]
               if primer.end>len(source) and source.is_circular else [[primer.start,primer.end]])
        mapped=remap(parts)
        if not mapped:continue
        if any(mapped[index][1]!=mapped[index+1][0] for index in range(len(mapped)-1)):continue
        left=min(a for a,b in mapped);right=max(b for a,b in mapped)
        if right-left!=sum(b-a for a,b in mapped):continue
        copied=Primer.from_dict(primer.to_dict());copied.start=left;copied.end=right
        result.primers.append(copied)
    return result
