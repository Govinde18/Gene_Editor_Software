"""Motif-directed synonymous edits, checked against every annotated CDS."""
from itertools import product,combinations
from Bio.Data.IUPACData import ambiguous_dna_values
from core.sequence import COMPLEMENT


def search_multi(template,feature,enzyme,action,max_codons):
    from cloning.pcr_workflows import silent_site_candidates
    from smart_tools.translation_exceptions import translated_codons
    from smart_tools.genetic_code import genetic_code
    from restriction.digest import find_sites
    from restriction.enzyme_db import ENZYME_DB
    # Reuse the existing strict eligibility checks, preserving backwards behaviour.
    singles=silent_site_candidates(template,feature,enzyme,action,max_codons=1)
    if len(singles)>=50:return singles
    if enzyme not in ENZYME_DB:raise ValueError('Unknown restriction enzyme')
    pattern=ENZYME_DB[enzyme]['pattern'];n=len(template);codons=translated_codons(template,feature)
    table=feature.qualifiers.get('transl_table',1);table=table[0] if isinstance(table,list) else table
    mapping,starts,_=genetic_code(table);by_position={p:i for i,(aa,positions) in enumerate(codons) for p in positions}
    choices=[];original=[]
    for i,(aa,positions) in enumerate(codons):
        old=''.join(template.seq[p] if feature.strand==1 else template.seq[p].translate(COMPLEMENT) for p in positions);original.append(old)
        choices.append(sorted({c for c,a in mapping.items() if a==aa}|(set(starts) if i==0 and aa=='M' else set())))
    expected={id(f):''.join(a for a,_ in translated_codons(template,f)) for f in template.features if f.type.upper()=='CDS'}
    old_sites=find_sites(template.seq,enzyme,template.is_circular);old_positions={s.position for s in old_sites};result=list(singles);seen={r['sequence'] for r in singles};attempts=0
    patterns={pattern,pattern.translate(COMPLEMENT)[::-1]}
    windows=range(n if template.is_circular else max(0,n-len(pattern)+1)) if action=='Add' else sorted({s.position for s in old_sites})
    for start in windows:
        positions=[(start+i)%n for i in range(len(pattern))];indices=sorted({by_position[p] for p in positions if p in by_position})
        if not indices:continue
        for motif in patterns if action=='Add' else (None,):
            wanted={p:set(ambiguous_dna_values[c]) for p,c in zip(positions,motif)} if motif else {}
            if motif and any(p not in by_position and template.seq[p] not in allowed for p,allowed in wanted.items()):continue
            options=[]
            for index in indices:
                valid=[]
                for candidate in choices[index]:
                    values={p:base if feature.strand==1 else base.translate(COMPLEMENT) for p,base in zip(codons[index][1],candidate)}
                    if all(values[p] in wanted[p] for p in values if p in wanted):valid.append(candidate)
                options.append(valid)
            if any(not v for v in options):continue
            if action=='Add':proposals=product(*options)
            else:
                def removing():
                    for count in range(1,min(max_codons,len(indices))+1):
                        for subset in combinations(range(len(indices)),count):
                            for alternative in product(*(v if i in subset else [original[index]] for i,(index,v) in enumerate(zip(indices,options)))):yield alternative
                proposals=removing()
            for proposal in proposals:
                changed=[index for index,codon in zip(indices,proposal) if codon!=original[index]]
                if not 1<=len(changed)<=max_codons:continue
                attempts+=1
                if attempts>5000:return sorted(result,key=lambda r:(len(r['changes']),r['sequence']))
                bases=list(template.seq)
                for index,codon in zip(indices,proposal):
                    for pos,base in zip(codons[index][1],codon):bases[pos]=base if feature.strand==1 else base.translate(COMPLEMENT)
                bases=''.join(bases)
                if bases in seen:continue
                seen.add(bases);sites={s.position for s in find_sites(bases,enzyme,template.is_circular)}
                if action=='Add' and not sites-old_positions or action=='Remove' and not old_positions-sites:continue
                candidate=template.clone();candidate.seq=bases
                if any(''.join(a for a,_ in translated_codons(candidate,f))!=expected[id(f)] for f in template.features if f.type.upper()=='CDS'):continue
                changes=[(i+1,a,b) for i,(a,b) in enumerate(zip(template.seq,bases)) if a!=b]
                result.append(dict(sequence=bases,changes=changes,sites_before=len(old_positions),sites_after=len(sites),codon=','.join(str(i+1) for i in changed),codons=[i+1 for i in changed]))
                if len(result)>=50:return sorted(result,key=lambda r:(len(r['changes']),r['sequence']))
    return sorted(result,key=lambda r:(len(r['changes']),r['sequence']))
