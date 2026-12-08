"""Deterministic in-silico annealing of two complementary oligonucleotides."""

from __future__ import annotations

from core.primers import reverse_complement
from core.sequence import Sequence, normalize_dna
from primer_design.tm_calculator import tm_nearest_neighbor


def anneal_oligos(top_oligo: str, bottom_oligo: str, name: str = "Annealed oligos",
                  fill_5prime_overhangs: bool = False) -> tuple[Sequence, dict]:
    """Build a linear DNA sequence from a perfectly matching oligo overlap.

    The first oligo is entered 5' to 3' as the top strand. The second is entered
    5' to 3' as the bottom strand. Its reverse complement is aligned to the top.
    Only a suffix-to-prefix exact overlap is accepted, matching the orientation
    used for a conventional oligo pair.
    """
    top = normalize_dna(top_oligo)
    bottom = normalize_dna(bottom_oligo)
    if not top or not bottom:
        raise ValueError("Enter both oligonucleotide sequences.")
    if max(len(top), len(bottom)) > 1000:
        raise ValueError("Oligonucleotides are limited to 1,000 bases each.")
    if (set(top) | set(bottom)) - set("ACGT"):
        raise ValueError("Oligo annealing requires unambiguous A, C, G and T bases.")

    bottom_as_top = reverse_complement(bottom)
    overlap = min(len(top), len(bottom_as_top))
    while overlap and top[-overlap:] != bottom_as_top[:overlap]:
        overlap -= 1
    if overlap < 2:
        raise ValueError("No reliable exact overlap was found. Check the oligo sequences and their orientation.")

    product_bases = top + bottom_as_top[overlap:]
    try:
        overlap_tm = tm_nearest_neighbor(top[-overlap:])
    except (ValueError, ZeroDivisionError):
        overlap_tm = None

    left_overhang = top[:-overlap]
    right_overhang = bottom_as_top[overlap:]
    report = {
        "overlap_length": overlap,
        "overlap_sequence": top[-overlap:],
        "overlap_tm_c": overlap_tm,
        "left_5prime_overhang": left_overhang,
        "right_5prime_overhang": reverse_complement(right_overhang),
        "filled_5prime_overhangs": bool(fill_5prime_overhangs),
    }
    comments = [
        "In-silico oligonucleotide annealing preview.",
        f"Perfect overlap: {overlap} bp ({report['overlap_sequence']}).",
        "Overlap Tm estimate: unavailable." if overlap_tm is None else f"Overlap Tm estimate: {overlap_tm:.1f} °C.",
        f"5′ overhangs: left {len(left_overhang)} bp; right {len(right_overhang)} bp.",
        "5′ overhang fill-in selected; filled regions are colored red." if fill_5prime_overhangs else "5′ overhangs remain unfilled in this model.",
        "Computational sequence model only; it does not predict reaction yield or experimental success.",
    ]
    product = Sequence(name=(name.strip() or "Annealed oligos"), seq=product_bases,
                       topology="linear", description="Double-stranded oligo annealing product",
                       comments="\n".join(comments))
    if fill_5prime_overhangs:
        if left_overhang:
            product.dna_colors.append({"start": 0, "end": len(left_overhang), "strand": 0, "color": "#d84a4a"})
        if right_overhang:
            start = len(top)
            product.dna_colors.append({"start": start, "end": len(product_bases), "strand": 0, "color": "#d84a4a"})
    return product, report
