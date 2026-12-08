"""Standard, annotated att1/att2 BP and LR crossover sequence models.

No inference of att family from a short core alone: site annotations are
required, with one unique canonical crossover core in each oriented site.
MultiSite, reverse layouts and origin-spanning sites are deliberately rejected.
"""
from dataclasses import dataclass
from core.sequence import Sequence
from core.features import Feature
from cloning.gibson import _rc

CORES = {1: "GTACAAA", 2: "GTACAAG"}


@dataclass
class Site:
    start: int
    end: int
    cut: int
    name: str


def _site(document, family, number):
    label = f"att{family}{number}"
    candidates = [f for f in document.features if f.label.lower().replace(" ", "").replace("_", "") == label.lower()]
    if len(candidates) != 1:
        raise ValueError(f"{document.name}: annotate exactly one {label} site")
    f = candidates[0]
    strand = 1 if number == 1 else -1
    if f.strand != strand or f.parts or not 0 <= f.start < f.end <= len(document):
        raise ValueError(f"{label}: this planner requires a contiguous {'forward' if strand == 1 else 'reverse'} site")
    seq = document.seq[f.start:f.end]
    motif = CORES[number] if strand == 1 else _rc(CORES[number])
    k = seq.find(motif)
    if k < 0 or seq.find(motif, k+1) >= 0:
        raise ValueError(f"{label}: expected exactly one canonical crossover core {motif}")
    # Manufacturer convention: before G of GTACAAA (att1), before C of
    # top-strand CTTGTAC (att2). Both substrates share the full core.
    return Site(f.start, f.end, f.start+k, label)


def plan_gateway(vector, donor, reaction="LR"):
    if any(s.file_metadata.get('strandedness')=='single' for s in (vector,donor)):
        raise ValueError('Gateway recombination requires double-stranded DNA sources.')
    if reaction not in ("BP", "LR"):
        raise ValueError("Select BP or LR recombination")
    if not vector.is_circular:
        raise ValueError("Open a circular donor/destination vector")
    if len(vector)+len(donor) > 200_000 or not donor.seq or set(vector.seq+donor.seq)-set("ACGT"):
        raise ValueError("Use unambiguous templates totaling no more than 200,000 bp")
    vf, df, result_family = ("P", "B", "L") if reaction == "BP" else ("R", "L", "B")
    v1, v2 = _site(vector, vf, 1), _site(vector, vf, 2)
    d1, d2 = _site(donor, df, 1), _site(donor, df, 2)
    if not (v1.end <= v2.start and d1.end <= d2.start):
        raise ValueError("Require site 1 before site 2; rotate the source origin or correct site orientation first")
    payload = donor.seq[d1.cut:d2.cut]
    seq = vector.seq[:v1.cut] + payload + vector.seq[v2.cut:]
    delta = len(payload)-(v2.cut-v1.cut)
    product = Sequence(name=f"{vector.name}_{reaction}", seq=seq, topology="circular",
                       description=f"Gateway {reaction} canonical att1/att2 sequence crossover")
    def copy_features(source, pieces):
        for f in source.features:
            if f.label.lower().startswith("att"):
                continue
            mapped = []
            for a, b in f.parts or [(f.start, f.end)]:
                region = next(((lo, hi, shift) for lo, hi, shift in pieces if lo <= a < b <= hi), None)
                if region is None:
                    break
                mapped.append([a+region[2], b+region[2]])
            else:
                product.features.append(f.copy(start=min(a for a,b in mapped), end=max(b for a,b in mapped), parts=mapped if f.parts else []))
    copy_features(vector, [(0, v1.cut, 0), (v2.cut, len(vector), delta)])
    copy_features(donor, [(d1.cut, d2.cut, v1.cut-d1.cut)])
    hybrid1 = (v1.start, v1.cut+d1.end-d1.cut)
    hybrid2 = (v1.cut+d2.start-d1.cut, v2.end+delta)
    for number, (a,b), strand in ((1,hybrid1,1),(2,hybrid2,-1)):
        product.features.append(Feature(name=f"att{result_family}{number}",type="misc_recomb", start=a,end=b,strand=strand))
    report = (f"Gateway {reaction} — canonical annotated-site sequence model\n"
              f"{v1.name} × {d1.name} → att{result_family}1; {v2.name} × {d2.name} → att{result_family}2\n"
              f"Transferred crossover-bounded region: {len(payload)} bp; product: {len(product)} bp circular.\n"
              "Site families come from your annotations; short core matches do not establish functional attachment sites.\n"
              "Review hybrid sites, coding frame, selectable markers and retained annotations.\n"
              "Only the primary construct is created; by-products, MultiSite, reaction efficiency and host selection are not simulated.")
    product.comments = report
    from core.assembly_junctions import attach_junctions
    attach_junctions(product,[(v1.name,d1.name,v1.cut,'Annotated att-site crossover convention'),(d2.name,v2.name,v1.cut+len(payload),'Annotated att-site crossover convention')])
    return product, report, [(v1.name,d1.name,seq[hybrid1[0]:hybrid1[1]]), (d2.name,v2.name,seq[hybrid2[0]:hybrid2[1]])]
