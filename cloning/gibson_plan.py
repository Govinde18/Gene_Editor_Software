"""PCR-tail Gibson planning for an opened vector and ordered insert templates.

Vector ends are retained; both insert primers receive homology tails. Adjacent
PCR inserts share a 2*tail-length junction; vector/insert junctions share one
tail length. Original template homology is never silently removed.
"""
from dataclasses import dataclass,field
from core.sequence import Sequence, normalize_dna, COMPLEMENT
from core.features import Feature
from cloning.gibson import GibsonAssembly,GibsonPrimer


@dataclass
class GibsonPlan:
    product: Sequence
    primers: list
    junctions: list
    pcr_products: list
    warnings: list
    annotation_counts: dict = field(default_factory=dict)

    def report(self):
        lines=[f"Gibson PCR-tail plan — {len(self.product):,} bp circular",
               "Vector ends retained; PCR amplification of each insert is required.",
               "Overlap setting is the homology tail on each insert primer.",
               "Between inserts, both tails contribute to the shared homology."]
        lines += [f'{j[0]} → {j[1]}: {len(j[2])} bp homology ({j[2]})' for j in self.junctions]
        lines += ["", "Insert PCR primers (5′→3′):"]
        for primer in self.primers:
            lines += [f"{primer.name}: {primer.sequence}",f"  Annealing Tm {primer.tm_annealing:.1f} °C; homology tail {len(primer.overlap_region)} nt"]
        from core.cloning_annotations import annotation_summary
        lines += ['',*annotation_summary(self.annotation_counts)]
        if self.warnings:lines += ["", "Review:"]+self.warnings
        return "\n".join(lines)


def plan_gibson(vector, inserts, start, end=None, overlap=20, target_tm=60, min_anneal=18, max_anneal=30):
    end=start if end is None else end
    if not vector.is_circular:raise ValueError("This workflow requires a circular vector; linear fragment assembly is not supported here.")
    if not 0<=start<=end<=len(vector):raise ValueError("Choose a valid vector insertion/replacement region")
    if not 1<=len(inserts)<=10:raise ValueError("Choose 1–10 insert fragments")
    if not 15<=overlap<=60 or not 15<=min_anneal<=max_anneal<=45:
        raise ValueError("Check overlap and minimum/maximum annealing lengths")
    original=normalize_dna(vector.seq)
    backbone=original[end:]+original[:start]
    parts=[(str(name).strip() or f"Insert {i+1}",normalize_dna(seq)) for i,(name,seq) in enumerate(inserts)]
    if any(set(seq)-set("ACGT") for _,seq in parts) or set(backbone)-set("ACGT"):
        raise ValueError("Gibson primer design requires unambiguous A/C/G/T templates")
    if len(backbone)<overlap or any(len(seq)<max(40,overlap,min_anneal) for _,seq in parts):
        raise ValueError("Keep sufficient backbone DNA and use inserts at least 40 bp and no shorter than the overlap/annealing settings")
    if len(original)+sum(len(seq) for _,seq in parts)>200_000:
        raise ValueError("This interactive assembly plan is limited to 200,000 total input bases")
    engine=GibsonAssembly();primers=[];pcr=[];warnings=[]
    rc=lambda s:s.translate(COMPLEMENT)[::-1]
    for i,(name,seq) in enumerate(parts):
        previous=parts[i-1][1] if i else backbone
        following=parts[i+1][1] if i+1<len(parts) else backbone
        left,right=previous[-overlap:],following[:overlap]
        forward=engine._extend_for_tm(seq,0,target_tm,min_anneal,max_anneal)
        reverse=engine._extend_for_tm_rc(seq,target_tm,min_anneal,max_anneal)
        for primer in (GibsonPrimer(f"{i+1}_{name}_F",left+forward,left,forward),
                       GibsonPrimer(f"{i+1}_{name}_R",rc(right)+reverse,rc(right),reverse)):
            primers.append(primer)
            if primer.tm_annealing<target_tm:warnings.append(f"{primer.name}: annealing Tm {primer.tm_annealing:.1f} °C below target {target_tm:g} °C")
            if len(primer.sequence)>65:warnings.append(f"{primer.name}: {len(primer.sequence)} nt; review primer length")
        pcr.append(left+seq+right)
    junctions=[(vector.name,parts[0][0],backbone[-overlap:])]
    junctions += [(parts[i][0],parts[i+1][0],parts[i][1][-overlap:]+parts[i+1][1][:overlap]) for i in range(len(parts)-1)]
    junctions.append((parts[-1][0],vector.name,backbone[:overlap]))
    inserted="".join(seq for _,seq in parts)
    product=Sequence(name=f"{vector.name}_Gibson",seq=original[:start]+inserted+original[end:],topology="circular",
                     description="Gibson PCR-tail assembly plan; vector plus ordered inserts")
    from core.cloning_annotations import transfer_segments
    segments=[]
    if start:segments.append((0,start,0,1))
    if end<len(vector):segments.append((end,len(vector),start+len(inserted),1))
    counts=transfer_segments(vector,product,segments,issues=warnings,report_outside=True)
    position=start
    for i,(name,seq) in enumerate(parts):
        product.features.append(Feature(name=name,start=position,end=position+len(seq),color=["#E87722","#4A90D9","#2ECC71"][i%3]))
        position+=len(seq)
    from core.assembly_junctions import attach_junctions
    boundaries=[start];offset=start
    for _,seq in parts:offset+=len(seq);boundaries.append(offset)
    attach_junctions(product,[(a,b,position,f'{len(shared)} bp shared homology: {shared}') for (a,b,shared),position in zip(junctions,boundaries)])
    return GibsonPlan(product,primers,junctions,pcr,warnings,{'vector':counts})
