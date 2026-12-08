"""Compact per-line annotation geometry, indexed independently of viewport paint."""
from bisect import bisect_left
from dataclasses import dataclass,field

@dataclass
class LineLayout:
    top_offset:int
    extra_y:int
    coding_rows:int
    primer_bottom_y:int
    feature_y:int
    orf_y:int
    height:int
    fwd_rows:int=0
    rev_rows:int=0
    feature_rows:int=0
    coding_lanes:list=field(default_factory=list)
    feature_entries:list=field(default_factory=list)
    orf_rows:dict=field(default_factory=dict)
    orf_entries:list=field(default_factory=list)
    coding_entries:list=field(default_factory=list)
    coding_entry_rows:list=field(default_factory=list)
    fwd_offsets:list=field(default_factory=list)
    rev_offsets:list=field(default_factory=list)
    fwd_height:int=0
    rev_height:int=0

def build_line_layouts(canvas):
    count=canvas.n_lines;width=canvas._bases_per_line
    region=getattr(canvas,'_focus_region',None)
    canvas._focus_lines=region.line_indices(width) if region is not None else []
    canvas._focus_line_set=set(canvas._focus_lines)
    if not count:return [],[0]
    features={};coding={};orfs={};orf_entries={}
    if canvas._show_features:
        for feature in canvas.sequence.display_features:
            if not feature.visible or feature.end<=feature.start:continue
            first=max(0,feature.start//width);last=min(count-1,(feature.end-1)//width)
            for line in range(first,last+1):features.setdefault(line,[]).append(feature)
    if canvas._show_translations:
        for index,(feature,cells) in enumerate(canvas._coding_tracks):
            key=('cds',id(feature));centres=canvas._protein_centres.get(key,[]);indices=canvas._protein_spatial_indices.get(key,[])
            for line in {centre//width for centre in centres if 0<=centre<len(canvas.sequence)}:
                a=bisect_left(centres,line*width);b=bisect_left(centres,(line+1)*width)
                counts={};entries=[]
                for centre,record in zip(centres[a:b],indices[a:b]):
                    row=counts.get(centre,0);counts[centre]=row+1;entries.append((record,row))
                coding.setdefault(line,[]).append((centres[a]-1,centres[b-1]+2,index,max(counts.values()),entries))
    if canvas._show_orfs:
        n=len(canvas.sequence)
        for orf in canvas._orfs:
            row=orf.frame-1+(0 if orf.strand==1 else 3)
            for a,b in [(orf.start,min(orf.end,n))]+([(0,orf.end-n)] if orf.end>n else []):
                for line in range(max(0,a//width),min(count-1,(b-1)//width)+1):
                    orfs.setdefault(line,set()).add(row);orf_entries.setdefault(line,[]).append((orf,a,b))
    layouts=[];offsets=[0]
    for line in range(count):
        start=line*width;end=min(len(canvas.sequence),start+width)
        fwd=max((row+1 for _,_,_,row in canvas._primer_rows.get((line,1),[])),default=0) if canvas._show_primers else 0
        rev=max((row+1 for _,_,_,row in canvas._primer_rows.get((line,-1),[])),default=0) if canvas._show_primers else 0
        enz=max((row+1 for _,_,row in canvas._enzyme_label_layout.get(line,[])),default=0) if canvas._show_enzymes else 0
        def primer_offsets(strand,count):
            heights=[0]*count
            for primer,_,_,row in canvas._primer_rows.get((line,strand),[]):
                if row<count:heights[row]=max(heights[row],canvas.primer_levels(primer))
            offsets=[];total=0
            for levels in heights:
                offsets.append(total);total+=canvas._primer_label_height+max(1,levels)*canvas._ch+14
            return offsets,total
        fwd_offsets,fwd_height=primer_offsets(1,fwd);rev_offsets,rev_height=primer_offsets(-1,rev)
        top=enz*canvas._enzyme_row_step+fwd_height+(10 if enz else 6)
        extra=top+(2 if canvas._show_complement else 1)*canvas._ch+6
        lanes=[];ends=[];coding_entries=[]
        for a,b,index,depth,records in sorted(coding.get(line,[])):
            lane=next(i for i in range(len(ends)+1) if all(row>=len(ends) or ends[row]<=a for row in range(i,i+depth)))
            while len(ends)<lane+depth:ends.append(-1)
            for row in range(lane,lane+depth):ends[row]=b
            lanes.append((index,lane))
            coding_entries.extend((index,record,lane+subrow) for record,subrow in records)
        bottom=extra+(len(ends)+len(canvas._visible_frames))*canvas._protein_step+2
        feature_y=bottom+(rev_height+4 if rev else 0)+3
        entries=[];occupied=[]
        for feature in sorted(features.get(line,[]),key=lambda f:(f.start,-(f.end-f.start))):
            a=max(feature.start,start)-start;b=min(feature.end,end)-start
            x1=canvas._x_for_index(a);x2=canvas._x_for_index(b-1)+canvas._cw
            row=next((i for i,ranges in enumerate(occupied) if not any(x1<right+2 and x2>left-2 for left,right in ranges)),len(occupied))
            if row==len(occupied):occupied.append([])
            occupied[row].append((x1,x2));entries.append((feature,a,b,row))
        orf_y=feature_y+(len(occupied)*13+2 if occupied else 0)+8
        orf_rows={row:i for i,row in enumerate(sorted(orfs.get(line,[])))}
        height=orf_y+len(orf_rows)*15+8
        coding_entries.sort(key=lambda entry:entry[2])
        layouts.append(LineLayout(top,extra,len(ends),bottom,feature_y,orf_y,height,fwd,rev,len(occupied),lanes,entries,orf_rows,orf_entries.get(line,[]),coding_entries,[entry[2] for entry in coding_entries],fwd_offsets,rev_offsets,fwd_height,rev_height))
        offsets.append(offsets[-1]+(height if canvas.line_is_focused(line) else 0))
    return layouts,offsets
