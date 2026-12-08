"""Reference-coordinate helpers shared by sequence rendering and selection."""


def compact_positions(positions):
    ranges=[]
    for pos in sorted(set(positions)):
        if ranges and ranges[-1][1]==pos:ranges[-1]=(ranges[-1][0],pos+1)
        else:ranges.append((pos,pos+1))
    return ranges


def feature_ranges(feature,length):
    if feature.parts:
        ranges=[tuple(part) for part in feature.parts]
    elif feature.end>length:
        ranges=[(feature.start,length),(0,feature.end-length)]
    elif feature.start>feature.end:
        ranges=[(feature.start,length),(0,feature.end)]
    else:ranges=[(feature.start,feature.end)]
    return [(a,b) for a,b in ranges if 0<=a<b<=length]
