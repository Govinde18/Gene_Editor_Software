"""Seed-anchored circular consensus verification using exact edit paths locally."""
from collections import Counter
from core.sequence import normalize_dna,COMPLEMENT


def verify_plasmid(reference,names,sequences,min_identity=80,read_qualities=None,min_quality=0):
    from rapidfuzz.distance import Levenshtein
    ref=normalize_dna(reference);n=len(ref)
    if not 50<=n<=200000 or not 1<=len(sequences)<=10 or len(names)!=len(sequences):raise ValueError('Use a circular reference of 50–200,000 bases and 1–10 consensus reads')
    depth=[0]*n;reads=[];differences=[];qualities=read_qualities or [None]*len(sequences)
    if len(qualities)!=len(sequences):raise ValueError('Quality/read counts differ')
    if not 50<=min_identity<=100 or not 0<=min_quality<=60:raise ValueError('Choose identity 50–100% and quality 0–60')
    doubled=ref+ref;seed=21
    for name,raw,qvalues in zip(names,sequences,qualities):
        query=normalize_dna(raw)
        if not .75*n<=len(query)<=1.25*n:raise ValueError('Whole-plasmid consensus length must be within 25% of the reference; use read coverage for shorter reads')
        if qvalues is not None and (len(qvalues)!=len(query) or any(v is not None and (type(v) is not int or not 0<=v<=100) for v in qvalues)):raise ValueError('Invalid consensus quality values')
        candidates=[]
        for strand,oriented in ((1,query),(-1,query.translate(COMPLEMENT)[::-1])):
            votes=Counter()
            for p in range(0,max(1,len(oriented)-seed+1),max(seed,(len(oriented)-seed)//20)):
                motif=oriented[p:p+seed]
                if set(motif)-set('ACGT'):continue
                locations=[];start=0
                while (start:=doubled.find(motif,start))>=0 and start<n and len(locations)<=10:locations.append(start);start+=1
                if len(locations)==1:votes[(locations[0]-p)%n]+=1
            starts=set()
            for origin,count in votes.most_common(8):starts.update((origin+d)%n for d in range(-2,3))
            maximum=int((1-min_identity/100)*max(n,len(oriented)))+2
            for start in starts:
                rotated=doubled[start:start+n];distance=Levenshtein.distance(rotated,oriented,score_cutoff=maximum)
                if distance<=maximum:candidates.append((distance,strand,start,oriented))
        if not candidates:raise ValueError('No supported circular origin was found; inspect sequence orientation, identity or repeat structure')
        candidates.sort(key=lambda v:(v[0],-v[1],v[2]));distance,strand,origin,oriented=candidates[0]
        if any(c[0]==distance and (c[1],c[2])!=(strand,origin) for c in candidates[1:]):
            reads.append(dict(name=name,strand=strand,start=0,end=0,identity=0,score=-distance,status='nonunique circular origin — excluded',differences=0,segments=[],insertions=[]));continue
        rotated=doubled[origin:origin+n];ops=Levenshtein.opcodes(rotated,oriented,score_hint=distance);segments=[];insertions=[];events=[];covered=set();matches=0;columns=0;oriented_q=qvalues if qvalues is None or strand==1 else qvalues[::-1]
        def put(start,text):
            while text:
                count=min(n-start,len(text));segments.append(dict(start=start,sequence=text[:count]));text=text[count:];start=0
        for tag,a,b,c,d in ops:
            position=(origin+a)%n
            if tag in ('equal','replace'):
                put(position,oriented[c:d]);columns+=b-a
                for offset,(x,y) in enumerate(zip(rotated[a:b],oriented[c:d])):
                    p=(position+offset)%n;low=min_quality and oriented_q is not None and (oriented_q[c+offset] is None or oriented_q[c+offset]<min_quality)
                    if x==y and x in 'ACGT':matches+=1
                    if y in 'ACGT' and x in 'ACGT' and not low:covered.add(p)
                    if low:events.append(dict(read=name,position=p+1,kind='low_quality',reference=x,observed=y))
                    elif x!=y or y not in 'ACGT':events.append(dict(read=name,position=p+1,kind='substitution' if y in 'ACGT' else 'unresolved',reference=x,observed=y))
            elif tag=='delete':
                put(position,'-'*(b-a));columns+=b-a;events.append(dict(read=name,position=position+1,kind='deletion',reference=rotated[a:b],observed='-'))
            else:
                columns+=d-c;insertions.append(dict(after=position,sequence=oriented[c:d]));events.append(dict(read=name,position=position,kind='insertion after',reference='-',observed=oriented[c:d]))
        ident=100*matches/max(1,columns);placed=ident>=min_identity
        if placed:
            for p in covered:depth[p]+=1
            differences.extend(events)
        reads.append(dict(name=name,strand=strand,start=origin+1,end=origin or n,identity=round(ident,2),score=-distance,status='placed' if placed else 'no supported placement — excluded',differences=len(events),segments=segments if placed else [],insertions=insertions if placed else [],wraps_origin=origin>0,quality_known=qvalues is not None))
    uncovered=[];start=None
    for p,v in enumerate(depth+[1]):
        if not v and start is None:start=p
        elif v and start is not None:uncovered.append([start+1,p]);start=None
    return dict(length=n,depth=depth,reads=reads,differences=differences,uncovered=uncovered,covered=sum(v>0 for v in depth),max_depth=max(depth),mean_depth=sum(depth)/n,min_identity=min_identity,min_quality=min_quality,circular=True,method='Unique 21-mer seeded origin candidates + exact minimum-edit paths; not statistical variant calling. Repetitive indel positions require manual review.')
