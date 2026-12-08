"""Bounded quality-aware read assembly, preserving aligned calls and provenance."""
from math import log,exp
from core.sequence import normalize_dna,COMPLEMENT


def _consensus(rows,quality):
    result=[];differences=[]
    for index,column in enumerate(zip(*rows)):
        observations=[(c,quality[r][index]) for r,c in enumerate(column) if c in 'ACGT']
        if not observations:result.append('N');continue
        if all(q is not None for c,q in observations):
            scores={base:sum(log(max(1e-9,1-min(.75,10**(-q/10)))) if c==base else log(max(1e-9,min(.75,10**(-q/10))/3)) for c,q in observations) for base in 'ACGT'}
        else:scores={base:sum(c==base for c,q in observations) for base in 'ACGT'}
        best=max(scores.values());chosen=[c for c,v in scores.items() if abs(v-best)<1e-8];result.append(chosen[0] if len(chosen)==1 else 'N')
        if len({c for c,q in observations})>1:differences.append(index)
    return ''.join(result),differences


def _reverse(contig):
    return dict(contig,rows=[r.translate(COMPLEMENT)[::-1] for r in contig['rows']],qualities=[q[::-1] for q in contig['qualities']],positions=[p[::-1] for p in contig['positions']],strands=[-s for s in contig['strands']],consensus=contig['consensus'].translate(COMPLEMENT)[::-1])


def _join(a,b,aligner,minimum,identity):
    paths=iter(aligner.align(a['consensus'],b['consensus']));first=next(paths,None)
    if first is None:return None
    second=next(paths,None)
    if second is not None and first.score==second.score and first.coordinates.tolist()!=second.coordinates.tolist():return None
    left,right=str(first[0]),str(first[1]);overlap=[(x,y) for x,y in zip(left,right) if x!='-' and y!='-']
    informative=[(x,y) for x,y in overlap if x in 'ACGT' and y in 'ACGT']
    ident=sum(x==y for x,y in informative)/max(1,len(informative))
    if len(informative)<minimum or ident<identity:return None
    # Gaps within the overlap are penalized in the acceptance identity as well.
    first_shared=next(i for i,(x,y) in enumerate(zip(left,right)) if x!='-' and y!='-')
    last_shared=max(i for i,(x,y) in enumerate(zip(left,right)) if x!='-' and y!='-')
    gap_count=sum(x=='-' or y=='-' for x,y in zip(left[first_shared:last_shared+1],right[first_shared:last_shared+1]))
    effective=sum(x==y for x,y in informative)/max(1,len(informative)+gap_count)
    if effective<identity:return None
    rows=[];qualities=[];positions=[]
    for parent,guide in ((a,left),(b,right)):
        for row,quality,source in zip(parent['rows'],parent['qualities'],parent['positions']):
            position=0;expanded=[];qvalues=[];mapped=[]
            for c in guide:
                if c=='-':expanded.append('-');qvalues.append(None);mapped.append(None)
                else:expanded.append(row[position]);qvalues.append(quality[position]);mapped.append(source[position]);position+=1
            rows.append(''.join(expanded));qualities.append(qvalues);positions.append(mapped)
    consensus,diffs=_consensus(rows,qualities)
    return dict(names=a['names']+b['names'],rows=rows,qualities=qualities,positions=positions,lengths=a['lengths']+b['lengths'],strands=a['strands']+b['strands'],consensus=consensus,differences=diffs,
                steps=a['steps']+b['steps']+[dict(left=a['names'],right=b['names'],overlap=len(informative),identity=effective)],score=float(first.score))


def assemble_reads(reads,min_overlap=40,min_identity=.95,trim_quality=20,auto_reverse=True):
    from Bio.Align import PairwiseAligner
    if not isinstance(reads,list) or not 2<=len(reads)<=30 or not 15<=min_overlap<=1000 or not .8<=min_identity<=1 or not 0<=trim_quality<=60:raise ValueError('Use 2–30 reads, overlap 15–1,000, identity 0.8–1 and Phred trimming 0–60')
    contigs=[];total=0;names=set();excluded=[]
    for r in reads:
        name=r.get('name','');seq=normalize_dna(r.get('sequence',''));quality=r.get('qualities') or [None]*len(seq)
        source_length=len(seq);positions=list(range(source_length))
        if not isinstance(name,str) or not name or name in names or len(name)>200 or any(c in name for c in '\r\n\t'):raise ValueError('Use unique single-line read names')
        names.add(name)
        if len(quality)!=len(seq) or any(q is not None and (type(q) is not int or not 0<=q<=100) for q in quality):raise ValueError('Invalid read quality values')
        if trim_quality and all(q is not None for q in quality):
            good=[i for i,q in enumerate(quality) if q>=trim_quality]
            if not good:excluded.append(name+': no calls meet the quality threshold');continue
            start,end=good[0],good[-1]+1;seq=seq[start:end];quality=quality[start:end];positions=positions[start:end]
        total+=len(seq)
        if len(seq)>5000 or total>50000:raise ValueError('Use reads up to 5,000 bases and 50,000 total calls')
        if len(seq)<min_overlap:excluded.append(name+': shorter than the minimum overlap');continue
        contigs.append(dict(names=[name],rows=[seq],qualities=[quality],positions=[positions],lengths=[source_length],strands=[1],consensus=seq,steps=[],differences=[]))
    if len(contigs)<2:raise ValueError('At least two reads must remain after trimming; '+ '; '.join(excluded))
    aligner=PairwiseAligner(mode='global',match_score=2,mismatch_score=-3,open_gap_score=-6,extend_gap_score=-1)
    aligner.target_end_gap_score=0;aligner.query_end_gap_score=0
    budget=0;cache={};warnings=[]
    while len(contigs)>1:
        best=None
        for i,a in enumerate(contigs):
            for j in range(i+1,len(contigs)):
                b=contigs[j];key=(tuple(a['names']),tuple(b['names']))
                if key not in cache:
                    budget+=len(a['consensus'])*len(b['consensus'])*(2 if auto_reverse else 1)
                    if budget>200000000:raise ValueError('Assembly exceeds 200 million alignment cells; assemble fewer reads per batch')
                    forward=_join(a,b,aligner,min_overlap,min_identity);reverse=_join(a,_reverse(b),aligner,min_overlap,min_identity) if auto_reverse else None
                    if forward and reverse and abs(forward['score']-reverse['score'])<1e-8 and forward['consensus']!=reverse['consensus']:candidate=None
                    else:candidate=max([c for c in (forward,reverse) if c],key=lambda c:c['score'],default=None)
                    cache[key]=candidate
                candidate=cache[key]
                if candidate and (best is None or candidate['score']>best[2]['score']):best=(i,j,candidate)
        if best is None:break
        i,j,joined=best;contigs=[c for k,c in enumerate(contigs) if k not in (i,j)]+[joined]
    result=[]
    for i,c in enumerate(contigs,1):
        alignment=dict(format='gge-alignment',version=1,name=f'Contig {i} read evidence',molecule='DNA',names=c['names'],rows=c['rows'],notes='Quality-weighted likelihood when all calls have known Phred scores; otherwise majority voting. Ties become N. Gap positions are retained; absence of a read is not evidence for a deletion.',read_qualities=c['qualities'],read_strands=c['strands'],source_coordinates=dict(version=1,positions=c['positions'],lengths=c['lengths'],directions=c['strands'],labels=['Original input calls: '+name for name in c['names']]))
        from core.alignment_io import validate_alignment
        result.append(dict(c,name=f'Contig {i}',alignment=validate_alignment(alignment)))
    return dict(contigs=result,excluded=excluded,method='Greedy affine-gap overlap assembly with ambiguity rejection; quality-aware consensus',warnings=warnings+['Consensus is computational; review trace peaks, conflicting bases and indels before accepting a construct.'])
