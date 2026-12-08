"""Persistent DNA colour regions and coordinate maintenance for local edits."""
from copy import deepcopy


def shift_regions(regions,start,end,insert_length):
    """Remove [start,end), then insert; newly inserted DNA is not custom coloured."""
    result=[];delta=insert_length-(end-start)
    for region in regions:
        a,b=region["start"],region["end"]
        pieces=[]
        if a<start:pieces.append((a,min(b,start)))
        if b>end:pieces.append((max(a,end)+delta,b+delta))
        for left,right in pieces:
            if right>left:result.append(dict(region,start=left,end=right))
    return result


def copy_display_metadata(target,source):
    for name in ("dna_colors","history_colors","hybridization","chemistry","file_metadata","workspace"):
        setattr(target,name,deepcopy(getattr(source,name)))


def nucleotide_color(base,mode):
    if mode=="GC Content":return "#159d9b" if base in "GC" else "#c98421" if base in "ATU" else None
    if mode=="Purine/Pyrimidine":return "#9d68ca" if base in "AG" else "#23a0a3" if base in "CTU" else None
    return {"A":"#43b978","C":"#579cf2","G":"#d8a83c","T":"#e56a77"}.get(base)


def remove_colors(regions,ranges,strand=0):
    result=deepcopy(regions)
    for left,right in ranges:
        updated=[]
        for region in result:
            a,b=region["start"],region["end"];which=region.get("strand",0)
            if b<=left or a>=right or (strand and which not in (0,strand)):
                updated.append(region);continue
            if a<left:updated.append(dict(region,end=left))
            if b>right:updated.append(dict(region,start=right))
            if strand and which==0:updated.append(dict(region,start=max(a,left),end=min(b,right),strand=-strand))
        result=updated
    return result


def validate_regions(regions,length):
    import re
    if not isinstance(regions,list):raise ValueError("Invalid DNA colour regions")
    result=[]
    for region in regions:
        if not isinstance(region,dict):raise ValueError("Invalid DNA colour region")
        start,end=region.get("start"),region.get("end")
        strand=region.get("strand",0);color=region.get("color","")
        if not (type(start) is int and type(end) is int and 0<=start<end<=length and strand in (-1,0,1)
                and isinstance(color,str) and re.fullmatch(r"#[0-9a-fA-F]{6}",color)):
            raise ValueError("Invalid DNA colour coordinates or colour")
        result.append(dict(start=start,end=end,strand=strand,color=color))
    return result
