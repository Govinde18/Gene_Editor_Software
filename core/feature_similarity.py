"""Bounded DNA alignment windows for larger common-feature catalogues."""
def candidate_windows(text,query):
    """Small inputs use exhaustive local alignment; large inputs use exact seeds.

    Seeded searches can miss highly diverged/short fragments. This is recorded
    in match evidence and the UI; a zero-hit result is not evidence of absence.
    """
    if len(text)*len(query)<=100_000:return [(0,len(text))],False
    k=13 if len(query)>=90 else 9 if len(query)>=45 else 5
    margin=max(24,len(query)//5);intervals=set();occurrences=0;anchors=[]
    for offset in range(len(query)-k+1):
        seed=query[offset:offset+k]
        if set(seed)-set('ACGT'):continue
        start=text.find(seed)
        while start>=0:
            occurrences+=1
            if occurrences>20_000:raise ValueError('Similarity search has too many repetitive seed matches; select fewer templates or a shorter target')
            anchors.append((start-offset,offset))
            start=text.find(seed,start+1)
    # A single chance seed is common when searching thousands of templates.
    # Require separated, approximately collinear anchors before allocating an
    # alignment matrix. This remains a seeded search, with its stated limits.
    anchors.sort();i=0;tolerance=max(3,len(query)//20)
    while i<len(anchors):
        j=i+1
        while j<len(anchors) and anchors[j][0]-anchors[i][0]<=tolerance:j+=1
        offsets=[offset for predicted,offset in anchors[i:j]]
        if offsets and max(offsets)-min(offsets)>=min(40,max(9,len(query)//10)):
            a=max(0,anchors[i][0]-margin);b=min(len(text),anchors[j-1][0]+len(query)+margin)
            if a<b:intervals.add((a,b))
        i=j
    merged=[]
    for a,b in sorted(intervals):
        if merged and a<=merged[-1][1]:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else:merged.append((a,b))
    return merged,True


def best_alignment(aligner,text,query,budget):
    windows,seeded=candidate_windows(text,query);best=None
    for a,b in windows:
        budget[0]+=(b-a)*len(query)
        if budget[0]>250_000_000:raise ValueError('Similarity search exceeds 250 million candidate alignment cells; select fewer templates or a smaller target')
        try:alignment=next(iter(aligner.align(text[a:b],query)))
        except StopIteration:continue
        target,reference=alignment.aligned
        if not len(target):continue
        rank=(alignment.score,-(a+int(target[0][0])))
        if best is None or rank>best[0]:best=(rank,alignment,a,seeded)
    return None if best is None else best[1:]
