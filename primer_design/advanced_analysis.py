"""Bounded IUPAC-pool Tm and Primer3 thermodynamic structure analysis."""
from itertools import product
from core.sequence import normalize_dna
from primer_design.tm_calculator import tm_nearest_neighbor

BASES=dict(A="A",C="C",G="G",T="T",R="AG",Y="CT",S="GC",W="AT",K="GT",M="AC",B="CGT",D="AGT",H="ACT",V="ACG",N="ACGT")


def expand_oligo(text,limit=256):
    seq=normalize_dna(text)
    if not 2<=len(seq)<=200:raise ValueError("Use a 2–200 base primer")
    count=1
    for c in seq:
        count*=len(BASES[c])
        if count>limit:raise ValueError(f"Degenerate pool exceeds {limit} variants; reduce ambiguity")
    return [''.join(s) for s in product(*(BASES[c] for c in seq))]


def analyze_oligos(sequence,partner="",tail="",target_tm=60):
    import primer3
    tail=normalize_dna(tail)
    if set(tail)-set("ACGT"):raise ValueError("Use an unambiguous 5′ cloning tail")
    variants=expand_oligo(sequence)
    partners=expand_oligo(partner) if partner.strip() else []
    if len(variants)*max(1,len(partners))>1024:raise ValueError("Cross-dimer assessment is limited to 1,024 variant pairs")
    # Equal abundance is explicit; total oligo concentration is 500 nM.
    tms=[tm_nearest_neighbor(s,primer_conc=500e-9/len(variants)) for s in variants]
    report=[f"Primer pool: {len(variants)} variants; annealing Tm {min(tms):.1f}–{max(tms):.1f} °C.",
        "DNA_NN3, Owczarzy salt correction; 50 mM Na, 1.5 mM Mg, 0.2 mM total dNTP; 500 nM total primer split equally across variants.",
        f"5′ cloning tail: {tail or '(none)'}; Tm uses the annealing segment; structures use the full oligo.",
        f"Target annealing Tm: {target_tm:g} °C."]
    if min(tms)<target_tm:report.append("Review: at least one variant is below the annealing Tm target.")
    full=[tail+s for s in variants]
    if max(map(len,full))>60 or (partners and max(map(len,partners))>60):
        report.append("Primer3 structure calculations omitted: full oligos must be at most 60 nt. No zero-risk result is inferred.")
        return '\n'.join(report)
    params=dict(mv_conc=50,dv_conc=1.5,dntp_conc=.2,dna_conc=500,temp_c=37)
    def worst(label,items):
        item=min(items,key=lambda row:row[1].dg)
        seq,result=item
        report.append(f"{label}: ΔG {result.dg/1000:.2f} kcal/mol, transition Tm {result.tm:.1f} °C; structure {'found' if result.structure_found else 'not found'}.")
        report.append(f"Assessed oligo(s): {seq}")
    worst("Hairpin",[(s,primer3.calc_hairpin(s,**params)) for s in full])
    worst("Self-dimer",[(s,primer3.calc_homodimer(s,**params)) for s in full])
    if partners:
        worst("Cross-dimer",[(a+' / '+b,primer3.calc_heterodimer(a,b,**params)) for a in full for b in partners])
    report.append("Primer3 thermodynamic model at 37 °C; dimer screening uses 500 nM as a conservative concentration for each assessed pair. Predictions are not measured folding or PCR efficiency.")
    return '\n'.join(report)
