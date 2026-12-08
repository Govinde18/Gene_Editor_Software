"""Explicit junction allocation for PCR-prepared homology assembly.

The required product is defined first; overlap tails never silently remove
template sequence. The legacy planner remains available for saved workflows.
"""
from dataclasses import dataclass,field
from math import isfinite

from cloning.gibson import GibsonAssembly, GibsonPrimer, _rc
from cloning.gibson_plan import plan_gibson


@dataclass
class HomologyPlan:
    product: object
    primers: list
    junctions: list
    pcr_products: list
    warnings: list
    method: str
    preparation: str
    allocation: str
    annotation_counts: dict = field(default_factory=dict)

    def report(self):
        lines = [f"{self.method} PCR-tail sequence plan — {len(self.product):,} bp circular",
                 f"Vector preparation: {self.preparation}; overlap allocation: {self.allocation}.",
                 "Exact terminal homology model; no yield or experimental-success prediction.",
                 "Overlap lengths describe the entire shared junction, not each primer tail."]
        lines += [f"{a} → {b}: {len(s)} bp ({s})" for a, b, s in self.junctions]
        lines += ["", "PCR primers (5′→3′):"]
        for p in self.primers:
            lines += [f"{p.name}: {p.sequence}",
                      f"  Tail {len(p.overlap_region)} nt; annealing {len(p.annealing_region)} nt, {p.tm_annealing:.1f} °C"]
        from core.cloning_annotations import annotation_summary
        lines += ['',*annotation_summary(self.annotation_counts)]
        if self.warnings:
            lines += ["", "Review:"] + self.warnings
        return "\n".join(lines)


def plan_homology(vector, inserts, start, end=None, overlap=20, target_tm=60,
                  min_anneal=18, max_anneal=30, *, method="Gibson",
                  preparation="Opened vector", allocation="Downstream tails",
                  junction_lengths=None):
    if method not in ("Gibson", "In-Fusion", "NEBuilder HiFi"):
        raise ValueError("Unknown homology assembly method")
    if preparation not in ("Opened vector", "PCR amplify vector"):
        raise ValueError("Choose opened-vector or PCR-vector preparation")
    if allocation not in ("Downstream tails", "Split across primers"):
        raise ValueError("Choose an overlap allocation")
    if allocation == "Split across primers" and preparation != "PCR amplify vector":
        raise ValueError("Split overlaps require PCR amplification of the vector")
    if not isfinite(target_tm) or not 45 <= target_tm <= 75:
        raise ValueError("Choose an annealing target between 45 and 75 °C")
    lengths = list(junction_lengths) if junction_lengths is not None else [overlap] * (len(inserts) + 1)
    if len(lengths) != len(inserts) + 1 or any(type(n) is not int or not 15 <= n <= 60 for n in lengths):
        raise ValueError("Supply one 15–60 bp overlap length per junction (inserts + 1)")
    # Reuse coordinate/feature validation, not the legacy tail design.
    source = vector
    if not vector.is_circular:
        if start != len(vector) or end not in (None, start):
            raise ValueError("A prepared linear vector must be used in full, with inserts joining its termini")
        source = vector.clone()
        source.topology = "circular"  # validation/annotation helper only; source is unchanged
    base = plan_gibson(source, inserts, start, end, max(lengths), target_tm, min_anneal, max_anneal)
    end = start if end is None else end
    backbone = vector.seq[end:] + vector.seq[:start]
    parts = [(vector.name or "Vector", backbone)] + [(str(n).strip() or f"Insert {i+1}", s.upper()) for i, (n, s) in enumerate(inserts)]
    count = len(parts)
    left_tails, right_tails = [""] * count, [""] * count
    junctions = []
    for j, length in enumerate(lengths):
        a, b = j, (j + 1) % count
        # A retained vector cannot receive PCR tails. At the closing junction,
        # assign the complete overlap to the upstream insert instead.
        from_a = length if b != 0 or preparation == "PCR amplify vector" else 0
        if allocation == "Split across primers":
            from_a = length // 2
        shared = parts[a][1][-from_a:] if from_a else ""
        from_b = length - from_a
        shared += parts[b][1][:from_b]
        left_tails[b] = parts[a][1][-from_a:] if from_a else ""
        right_tails[a] = parts[b][1][:from_b]
        junctions.append((parts[a][0], parts[b][0], shared))
    engine, primers, pcr = GibsonAssembly(), [], []
    warnings = [s for s in base.warnings if s.startswith(("Feature ","Primer ","Annotation "))]
    for i, (name, seq) in enumerate(parts):
        if i == 0 and preparation == "Opened vector":
            pcr.append(seq)
            continue
        prefix = "Vector" if i == 0 else str(i) + "_" + name
        f = engine._extend_for_tm(seq, 0, target_tm, min_anneal, max_anneal)
        r = engine._extend_for_tm_rc(seq, target_tm, min_anneal, max_anneal)
        primers += [GibsonPrimer(prefix + "_F", left_tails[i] + f, left_tails[i], f),
                    GibsonPrimer(prefix + "_R", _rc(right_tails[i]) + r, _rc(right_tails[i]), r)]
        pcr.append(left_tails[i] + seq + right_tails[i])
    for p in primers:
        if p.tm_annealing < target_tm:
            warnings.append(f"{p.name}: annealing Tm below target")
        if p.length > 65:
            warnings.append(f"{p.name}: {p.length} nt; review long oligo")
    # Independently reconstruct the circular molecule from all prepared pieces.
    assembled = pcr[0]
    for i in range(1, count):
        n = lengths[i-1]
        if assembled[-n:] != pcr[i][:n]:
            raise ValueError("Prepared PCR products do not share the designed terminal homology")
        assembled += pcr[i][n:]
    n = lengths[-1]
    if assembled[-n:] != assembled[:n]:
        raise ValueError("Prepared products cannot close the circular junction")
    assembled = assembled[:-n]
    expected = base.product.seq
    if len(assembled) != len(expected) or assembled not in expected + expected:
        raise ValueError("Prepared-fragment simulation does not reproduce the intended product")
    if method == "In-Fusion" and any(n > 21 for n in lengths):
        warnings.append("In-Fusion: manufacturer recommends 15 bp for one insert, 20 bp for multiple inserts; overlaps above 21 bp are outside its recommendation.")
    if method == "NEBuilder HiFi":
        if any(n > 30 for n in lengths):
            warnings.append("NEBuilder HiFi: overlaps above 30 bp are outside the cited guideline range.")
        if count > 5 and any(n < 20 for n in lengths):
            warnings.append("NEBuilder HiFi: review longer overlaps for complex multi-fragment assemblies.")
        if any(len(s) < 200 for _, s in parts[1:]):
            warnings.append("NEBuilder HiFi: short inserts require separate manufacturer guidance on fragment molarity.")
    base.product.name = f"{vector.name}_{method.replace(' ', '').replace('-', '')}"
    base.product.description = f"{method} exact-homology sequence plan"
    plan = HomologyPlan(base.product, primers, junctions, pcr, warnings, method, preparation, allocation,dict(base.annotation_counts))
    from core.assembly_junctions import attach_junctions,read_junctions
    boundaries=[r['boundary'] for r in read_junctions(base.product)['junctions']]
    attach_junctions(base.product,[(a,b,position,f'{len(shared)} bp shared homology: {shared}') for (a,b,shared),position in zip(junctions,boundaries)])
    base.product.comments = plan.report()
    return plan
