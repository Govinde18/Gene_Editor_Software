"""Bounded, explicit PCR products and sequence-edit proposals."""
from core.sequence import Sequence,normalize_dna,COMPLEMENT
from core.chemistry import pcr_chemistry


def _dna(text):
    seq=normalize_dna(text)
    if not seq or set(seq)-set("ACGT"):raise ValueError("Use unambiguous A/C/G/T DNA")
    return seq


def overlap_extension(parts,minimum=15):
    if not 2<=len(parts)<=20 or not 12<=minimum<=100:raise ValueError("Use 2–20 PCR fragments and a 12–100 bp minimum overlap")
    seqs=[_dna(s) for _,s in parts]
    if sum(map(len,seqs))>200_000:raise ValueError("Limit total PCR fragment input to 200 kb")
    assembled=seqs[0];junctions=[]
    for i,seq in enumerate(seqs[1:],1):
        candidates=[n for n in range(minimum,min(len(seqs[i-1]),len(seq),1000)+1) if seqs[i-1][-n:]==seq[:n]]
        if not candidates:raise ValueError(f"No exact terminal overlap before fragment {i+1}")
        n=max(candidates)
        if n==len(seq) or n==len(seqs[i-1]):raise ValueError("A fragment is fully contained in an overlap; review fragment boundaries")
        assembled+=seq[n:];junctions.append((parts[i-1][0],parts[i][0],n))
    report="Overlap-extension PCR — exact ordered fragment fusion\n"+'\n'.join(f"{a} → {b}: {n} bp" for a,b,n in junctions)+"\nLongest exact overlap used at each boundary (up to 1,000 bp). Product is linear; no reaction yield is predicted. Source annotations are not transferred."
    product=Sequence(name="Overlap_extension_PCR",seq=assembled,topology="linear",chemistry=pcr_chemistry(),comments=report)
    return product,report


def primer_pcr(template,forward,reverse,anneal_forward=None,anneal_reverse=None,max_mismatches=2,anchor=12):
    f,r=_dna(forward),_dna(reverse)
    source=_dna(template.seq);n=len(source)
    af=len(f) if anneal_forward is None else anneal_forward
    ar=len(r) if anneal_reverse is None else anneal_reverse
    if n>200_000 or max(len(f),len(r))>200 or not 8<=anchor<=30 or not anchor<=af<=len(f) or not anchor<=ar<=len(r) or not 0<=max_mismatches<=5:
        raise ValueError("Check PCR limits, annealing lengths and 3′ anchor (8–30 nt)")
    text=source+source if template.is_circular else source
    def occurrences(pattern):
        import re
        values=[m.start() for m in re.finditer('(?='+pattern+')',text)]
        if len(values)>2000:raise ValueError("Too many primer seed sites; use a more specific 3′ anchor")
        return values
    fsites=[];rsites=[]
    for k in occurrences(f[-anchor:]):
        start=k-(af-anchor)
        if start<0 or start>=n or start+af>len(text):continue
        mismatch=sum(a!=b for a,b in zip(f[-af:],text[start:start+af]))
        if mismatch<=max_mismatches:fsites.append((start,mismatch))
    rbind=r[-ar:].translate(COMPLEMENT)[::-1]
    for start in occurrences(r[-anchor:].translate(COMPLEMENT)[::-1]):
        if start+ar>len(text):continue
        mismatch=sum(a!=b for a,b in zip(rbind,text[start:start+ar]))
        if mismatch<=max_mismatches:rsites.append((start,mismatch))
    if len(fsites)*len(rsites)>20_000:raise ValueError("Too many candidate primer pairs; increase primer specificity")
    pairs=[(a,b,x,y) for a,x in fsites for b,y in rsites if a+af<=b and b+ar-a<=n]
    if len(pairs)!=1:raise ValueError(f"Expected one inward-facing primer pair; found {len(pairs)}. Adjust primers/annealing lengths.")
    a,b,x,y=pairs[0]
    bases=f+text[a+af:b]+r.translate(COMPLEMENT)[::-1]
    report=(f"Primer-directed PCR — {len(bases)} bp linear\nForward annealing: {af} nt, {x} mismatch(es); reverse: {ar} nt, {y} mismatch(es).\n"
            f"Exact 3′ anchor: {anchor} nt; forward 5′ tail: {len(f)-af} nt; reverse 5′ tail: {len(r)-ar} nt.\n"
            "Primer bases replace their corresponding template regions; 5′ tails are retained. PCR product is unmethylated with unphosphorylated blunt ends by default.\nSource annotations are not transferred. Amplification efficiency and tolerance of mismatches are not predicted.")
    product=Sequence(name=f"{template.name}_PCR",seq=bases,topology="linear",chemistry=pcr_chemistry(),comments=report)
    return product,report


def mutation_proposal(template,start,end,replacement,flank=20):
    replacement=normalize_dna(replacement)
    if set(replacement)-set("ACGT") or not 0<=start<=end<=len(template) or not 15<=flank<=40:
        raise ValueError("Choose valid edit coordinates, unambiguous replacement and 15–40 bp primer flanks")
    if len(template)>200_000 or len(replacement)>1000:raise ValueError("Mutation proposal exceeds interactive limits")
    if start<flank or end+flank>len(template):raise ValueError("Keep the requested primer flanks on both sides; rotate circular DNA before editing near its origin")
    oligo=_dna(template.seq[start-flank:start]+replacement+template.seq[end:end+flank])
    if len(oligo)>150:raise ValueError("Mutation-spanning primers exceed 150 nt; use a fragment assembly design")
    product=template.clone();product.delete_bases(start,end);product.insert_bases(start,replacement)
    product.name=template.name+"_mutant_proposal";product.chemistry=pcr_chemistry()
    if product.is_circular:
        product.chemistry.update(left_type="unknown",right_type="unknown")
    report=(f"Defined mutation proposal: replace reference bases {start+1}–{end} with {replacement or '(deletion)'}.\n"
            f"Complementary mutation-spanning primers (5′→3′):\nF: {oligo}\nR: {oligo.translate(COMPLEMENT)[::-1]}\n"
            "This is a desired sequence plus primer proposal, not a simulation of a particular whole-plasmid mutagenesis kit. Review primer thermodynamics and choose a validated amplification/ligation protocol. Positional translation exceptions require review after editing.")
    product.comments=report
    return product,report


def silent_site_candidates(template,feature,enzyme,action="Add",max_codons=1):
    if type(max_codons) is not int or not 1<=max_codons<=3:raise ValueError('Choose 1–3 synonymous codons')
    if max_codons>1:
        from cloning.silent_multi import search_multi
        return search_multi(template,feature,enzyme,action,max_codons)
    from restriction.digest import find_sites
    from smart_tools.translation_exceptions import translated_codons
    from smart_tools.genetic_code import genetic_code
    if action not in ("Add","Remove") or feature.type.upper()!="CDS" or len(template)>20_000:
        raise ValueError("Select a CDS in a document up to 20 kb and choose Add or Remove")
    if feature.parts or "transl_except" in feature.qualifiers or "ribosomal_slippage" in feature.qualifiers:
        raise ValueError("Silent-site search currently requires a contiguous CDS without programmed exceptions")
    codons=translated_codons(template,feature)
    if not codons or len(codons)>200:raise ValueError("Select a CDS with 1–200 complete codons for bounded silent-site search")
    if set(template.seq)-set("ACGT"):raise ValueError("Silent-site search requires unambiguous DNA")
    table=feature.qualifiers.get("transl_table",1)
    if isinstance(table,list):table=table[0]
    mapping,starts,_=genetic_code(table)
    original={s.position for s in find_sites(template.seq,enzyme,template.is_circular)}
    all_cds=[f for f in template.features if f.type.upper()=="CDS"]
    expected={id(f):''.join(a for a,_ in translated_codons(template,f)) for f in all_cds}
    results=[]
    for index,(aa,indices) in enumerate(codons):
        alternatives=[c for c,a in mapping.items() if a==aa]
        if index==0 and aa=="M":alternatives=list(set(alternatives)|set(starts))
        for codon in sorted(alternatives):
            changed=list(template.seq)
            for pos,base in zip(indices,codon):changed[pos]=base if feature.strand==1 else base.translate(COMPLEMENT)
            bases=''.join(changed)
            if bases==template.seq:continue
            sites={s.position for s in find_sites(bases,enzyme,template.is_circular)}
            if (action=="Add" and not sites-original) or (action=="Remove" and not original-sites):continue
            proposal=template.clone();proposal.seq=bases
            if any(''.join(a for a,_ in translated_codons(proposal,f))!=expected[id(f)] for f in all_cds):continue
            changes=[(i+1,a,b) for i,(a,b) in enumerate(zip(template.seq,bases)) if a!=b]
            results.append(dict(sequence=bases,changes=changes,sites_before=len(original),sites_after=len(sites),codon=index+1))
            if len(results)>=50:return results
    return sorted(results,key=lambda r:(len(r['changes']),r['codon'],r['sequence']))
