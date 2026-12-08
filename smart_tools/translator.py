"""Translation viewer — DNA → protein."""

from __future__ import annotations
from .orf_finder import translate, CODON_TABLE

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


class Translator:
    def translate(self, seq: str, frame: int = 1, strand: int = 1) -> str:
        """Translate seq in given frame (1/2/3) on given strand (1/-1)."""
        s = seq.upper() if strand == 1 else _rc(seq.upper())
        offset = frame - 1
        return translate(s[offset:])

    def all_frames(self, seq: str) -> dict[str, str]:
        """Return translation in all 6 reading frames."""
        results = {}
        for strand, label_prefix, s in [(1, "+", seq.upper()), (-1, "-", _rc(seq.upper()))]:
            for frame in range(1, 4):
                label = f"{label_prefix}{frame}"
                results[label] = translate(s[frame - 1:])
        return results

    def codon_usage(self, seq: str) -> dict[str, int]:
        """Count codon occurrences in seq (must already be in-frame)."""
        seq = seq.upper()
        counts = {}
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i+3]
            if len(codon) == 3:
                counts[codon] = counts.get(codon, 0) + 1
        return counts
