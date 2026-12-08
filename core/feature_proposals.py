"""Conservative initial choices for overlapping library annotation definitions."""
from .feature_library import feature_key

KINDS={'promoter','terminator','polyA_signal','rep_origin','protein_bind','primer_bind','misc_recomb','misc_feature'}


def _span(feature):return sum(b-a for a,b in feature.parts or [(feature.start,feature.end)])


def _overlap(a,b):
    return sum(max(0,min(y,v)-max(x,u)) for x,y in a.parts or [(a.start,a.end)] for u,v in b.parts or [(b.start,b.end)])


def recommend_proposals(features,existing):
    """Return unchecked alternatives and plain-language review explanations.

    Only noncoding/site definitions of the same type are compared. CDSs and
    distinct feature types remain independent. DNA and all proposals are intact.
    Circular parts are intersected in physical reference coordinates.
    """
    unchecked=set();notes={};parents=list(range(len(features)))
    def find(i):
        while parents[i]!=i:parents[i]=parents[parents[i]];i=parents[i]
        return i
    def exact(f):
        return f.qualifiers.get('gge_match_method')=='exact_dna' and float(f.qualifiers.get('gge_match_identity',0))==float(f.qualifiers.get('gge_match_coverage',0))==1
    eligible=[i for i,f in enumerate(features) if f.type in KINDS and exact(f)]
    spans={i:_span(features[i]) for i in eligible};comparisons=0
    for kind in KINDS:
        intervals=sorted((a,b,i) for i in eligible if features[i].type==kind for a,b in features[i].parts or [(features[i].start,features[i].end)])
        active=[];compared=set()
        for a,b,i in intervals:
            active=[(end,j) for end,j in active if end>a]
            for end,j in active:
                pair=tuple(sorted((i,j)))
                if i==j or pair in compared:continue
                compared.add(pair);comparisons+=1
                if comparisons>200_000:
                    return set(eligible),{row:'Dense overlapping site definitions require individual review; automatic overlap recommendations were bounded.' for row in eligible}
                if kind=='misc_feature' and features[i].name.casefold()!=features[j].name.casefold():continue
                if _overlap(features[i],features[j])>=.8*min(spans[i],spans[j]):parents[find(j)]=find(i)
            active.append((b,i))
    groups={}
    for i in eligible:groups.setdefault(find(i),[]).append(i)
    for group in groups.values():
        if len(group)<2:continue
        conflict=features[group[0]].type=='promoter' and len({features[i].strand for i in group})>1
        # Original built-in names have established narrower annotations. Prefer
        # those where available; otherwise prefer the longest full DNA evidence.
        preferred={'T7 promoter','bla promoter','pMB1 origin (pUC variant)','p15A origin of replication','lac operator (repressor binding)','M13 reverse priming motif'}
        keep=None if conflict else min(group,key=lambda i:(not bool(features[i].qualifiers.get('gge_library_file')),features[i].name not in preferred,-_span(features[i]),features[i].name))
        if keep is not None and any(feature_key(features[i])[1:] in existing for i in group):keep=None
        for i in group:
            if i!=keep:unchecked.add(i)
            if conflict:notes[i]='Overlapping promoter definitions disagree on strand. No definition in this group is preselected; review source evidence and choose explicitly.'
            elif keep is None:notes[i]='Alternative library definitions overlap an existing annotation at this site. Review before adding another definition.'
            else:notes[i]='Alternative library definitions overlap this site. Only '+features[keep].name+' is preselected; other definitions remain available for manual selection.'
    return unchecked,notes
