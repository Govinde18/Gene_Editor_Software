"""Bounded pairwise DNA alignment with explicit scoring and strand selection."""
from dataclasses import dataclass
from core.sequence import normalize_dna, COMPLEMENT

@dataclass
class AlignmentResult:
    text: str
    score: float
    identity: float
    matches: int
    mismatches: int
    gaps: int
    strand: int

def align_dna(reference, query, mode="global", both_strands=True):
    from Bio.Align import PairwiseAligner
    reference, query = normalize_dna(reference), normalize_dna(query)
    if not reference or not query:
        raise ValueError("Both sequences must contain DNA")
    if len(reference) * len(query) > 25_000_000:
        raise ValueError("This pair is too large for interactive alignment. Select a shorter reference region (length product limit: 25 million).")
    if mode not in ("global", "local"):
        raise ValueError("Choose global or local alignment")
    aligner = PairwiseAligner(mode=mode, match_score=2, mismatch_score=-1,
                             open_gap_score=-5, extend_gap_score=-0.5)
    candidates = [(query, 1)]
    if both_strands: candidates.append((query.translate(COMPLEMENT)[::-1], -1))
    best = None
    for sequence, strand in candidates:
        alignments = aligner.align(reference, sequence)
        try: alignment = alignments[0]
        except IndexError: continue
        if best is None or alignment.score > best[0].score:
            best = (alignment, strand)
    if best is None:
        raise ValueError("No positive-scoring local alignment found")
    alignment, strand = best
    a, b = alignment[0], alignment[1]
    gaps = sum(x == "-" or y == "-" for x, y in zip(a, b))
    matches = sum(x == y and x in "ACGT" for x, y in zip(a, b))
    mismatches = len(a) - gaps - matches
    return AlignmentResult(str(alignment), alignment.score, 100 * matches / max(1, len(a)),
                           matches, mismatches, gaps, strand)
