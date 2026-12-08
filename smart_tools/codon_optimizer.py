"""Codon optimizer — replaces rare codons with the most frequent synonym."""

from __future__ import annotations
from .orf_finder import translate

# E. coli K-12 codon usage table (frequency per 1000 codons, simplified)
ECOLI_CODON_USAGE: dict[str, dict[str, float]] = {
    "F": {"TTT": 22.0, "TTC": 16.5},
    "L": {"TTA": 13.9, "TTG": 13.1, "CTT": 10.9, "CTC": 10.1, "CTA": 3.8, "CTG": 52.8},
    "I": {"ATT": 30.3, "ATC": 25.0, "ATA": 7.0},
    "M": {"ATG": 27.4},
    "V": {"GTT": 18.1, "GTC": 15.3, "GTA": 10.7, "GTG": 26.1},
    "S": {"TCT": 15.2, "TCC": 8.8, "TCA": 7.2, "TCG": 8.8, "AGT": 9.0, "AGC": 16.1},
    "P": {"CCT": 9.1, "CCC": 5.4, "CCA": 8.4, "CCG": 23.3},
    "T": {"ACT": 11.4, "ACC": 23.4, "ACA": 7.2, "ACG": 14.4},
    "A": {"GCT": 18.9, "GCC": 25.5, "GCA": 20.4, "GCG": 33.6},
    "Y": {"TAT": 16.2, "TAC": 12.3},
    "*": {"TAA": 1.0, "TAG": 0.3, "TGA": 1.2},
    "H": {"CAT": 12.8, "CAC": 9.7},
    "Q": {"CAA": 15.4, "CAG": 28.9},
    "N": {"AAT": 18.5, "AAC": 22.4},
    "K": {"AAA": 33.6, "AAG": 10.5},
    "D": {"GAT": 31.5, "GAC": 19.1},
    "E": {"GAA": 39.0, "GAG": 17.8},
    "C": {"TGT": 5.1, "TGC": 6.5},
    "W": {"TGG": 15.1},
    "R": {"CGT": 20.9, "CGC": 21.5, "CGA": 3.6, "CGG": 5.4, "AGA": 2.1, "AGG": 1.2},
    "G": {"GGT": 24.5, "GGC": 29.6, "GGA": 8.0, "GGG": 11.0},
}

# Best codon per amino acid (highest usage)
BEST_CODON: dict[str, str] = {
    aa: max(codons, key=lambda c: codons[c])
    for aa, codons in ECOLI_CODON_USAGE.items()
}


class CodonOptimizer:
    def __init__(self, usage_table: dict = None):
        self.usage = usage_table or ECOLI_CODON_USAGE
        self.best = {
            aa: max(codons, key=lambda c: codons[c])
            for aa, codons in self.usage.items()
        }

    def optimize(self, dna_seq: str) -> tuple[str, float]:
        """Return (optimized_sequence, cai_score).

        CAI (simplified): geometric mean of relative adaptiveness of each codon.
        """
        import math
        seq = dna_seq.upper()
        optimized = []
        log_cai = 0.0
        count = 0

        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i+3]
            aa = self._codon_to_aa(codon)
            if aa is None or aa == "*":
                optimized.append(self.best.get("*", "TAA") if aa == "*" else codon)
                continue
            best = self.best.get(aa, codon)
            optimized.append(best)
            # CAI contribution
            synonyms = self.usage.get(aa, {})
            max_usage = max(synonyms.values()) if synonyms else 1.0
            codon_usage = synonyms.get(codon, 0.1)
            log_cai += math.log(codon_usage / max_usage)
            count += 1

        cai = math.exp(log_cai / count) if count > 0 else 0.0
        return "".join(optimized), round(cai, 3)

    def _codon_to_aa(self, codon: str) -> str:
        from .orf_finder import CODON_TABLE
        return CODON_TABLE.get(codon.upper())

    def codon_frequency(self, dna_seq: str) -> dict[str, float]:
        """Return relative frequency of each codon in the given sequence."""
        seq = dna_seq.upper()
        counts: dict[str, int] = {}
        total = 0
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i+3]
            if len(codon) == 3:
                counts[codon] = counts.get(codon, 0) + 1
                total += 1
        return {c: n / total for c, n in counts.items()} if total else {}


# ---------------------------------------------------------------------- #
# Back-translation (protein -> DNA)
# ---------------------------------------------------------------------- #
def back_translate(protein: str, mode: str = "best", usage_table: dict | None = None,
                   seed: int | None = None) -> str:
    """Back-translate a protein sequence using E. coli codon usage.

    mode = "best"      : always the most frequent codon (max CAI, low diversity)
    mode = "weighted"  : sample codons proportionally to usage (avoids repeats)
    Stop symbol '*' -> TAA.  Unknown letters are skipped.
    """
    import random
    rng = random.Random(seed)
    usage = usage_table or ECOLI_CODON_USAGE
    best = {aa: max(c, key=lambda k: c[k]) for aa, c in usage.items()}
    out = []
    for aa in protein.upper():
        if aa not in usage:
            continue
        if aa == "*":
            out.append("TAA")
            continue
        if mode == "weighted":
            codons = list(usage[aa].items())
            total = sum(w for _, w in codons)
            r = rng.uniform(0, total)
            acc = 0.0
            pick = codons[-1][0]
            for codon, w in codons:
                acc += w
                if r <= acc:
                    pick = codon
                    break
            out.append(pick)
        else:
            out.append(best[aa])
    return "".join(out)
