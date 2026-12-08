"""Hairpin, self-dimer, and cross-dimer detection with energy scoring."""

from __future__ import annotations
from dataclasses import dataclass, field

COMPLEMENT = str.maketrans("ACGT", "TGCA")

# Stacking free energies (dG at 37 °C, kcal/mol) — simplified from SantaLucia 1998
_DG37: dict[str, float] = {
    "AA": -1.0, "TT": -1.0, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.28,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}


def reverse_complement(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


@dataclass
class HairpinResult:
    found: bool = False
    stem_len: int = 0
    loop_len: int = 0
    dg: float = 0.0        # kcal/mol
    stem_5p: str = ""
    stem_3p: str = ""
    position: int = 0

    def summary(self) -> str:
        if not self.found:
            return "No hairpin detected"
        return (f"Hairpin: {self.stem_len}bp stem, {self.loop_len}nt loop, "
                f"dG={self.dg:.1f} kcal/mol  ({self.stem_5p}…loop…{self.stem_3p})")


@dataclass
class DimerResult:
    found: bool = False
    bp_count: int = 0
    dg: float = 0.0
    dtype: str = ""         # '3prime' | 'internal'
    align_str: str = ""     # visual alignment

    def summary(self) -> str:
        if not self.found:
            return "No dimer detected"
        return (f"{self.dtype.replace('_', ' ').title()} dimer: "
                f"{self.bp_count} bp, dG={self.dg:.1f} kcal/mol\n{self.align_str}")


@dataclass
class SecondaryStructureReport:
    hairpin: HairpinResult = field(default_factory=HairpinResult)
    self_dimer: DimerResult = field(default_factory=DimerResult)
    cross_dimer: DimerResult = field(default_factory=DimerResult)
    gc_clamp: bool = False
    three_prime_stability: float = 0.0   # dG of last 5 bases


def _stacking_dg(seq: str) -> float:
    """Sum of stacking dG for a duplex region."""
    dg = 0.0
    s = seq.upper()
    for i in range(len(s) - 1):
        dg += _DG37.get(s[i:i+2], -1.0)
    return round(dg, 2)


def _count_complementary(s1: str, s2_rc: str) -> int:
    """Count contiguous complementary bases (s2_rc already RC'd)."""
    return sum(1 for a, b in zip(s1, s2_rc) if a == b)


def _find_best_alignment(seq1: str, seq2_rc: str, min_bp: int = 5) -> tuple[int, int, str]:
    """Slide seq2_rc along seq1, find longest contiguous match.
    Returns (best_bp, offset, visual_alignment).
    """
    best_bp = 0
    best_offset = 0
    n1, n2 = len(seq1), len(seq2_rc)
    for offset in range(-(n2 - min_bp), n1):
        bp = 0
        max_run = 0
        run = 0
        for j in range(n2):
            i = offset + j
            if 0 <= i < n1 and seq1[i] == seq2_rc[j]:
                run += 1
                max_run = max(max_run, run)
            else:
                run = 0
        if max_run > best_bp:
            best_bp = max_run
            best_offset = offset
    # Build alignment string
    lines = ["", "", ""]
    for j in range(n2):
        i = best_offset + j
        if 0 <= i < n1 and seq1[i] == seq2_rc[j]:
            lines[0] += seq1[i] if 0 <= i < n1 else " "
            lines[1] += "|"
            lines[2] += seq2_rc[j]
        else:
            lines[0] += seq1[i] if 0 <= i < n1 else " "
            lines[1] += " "
            lines[2] += seq2_rc[j]
    align = f"  5'-{lines[0]}-3'\n     {lines[1]}\n  3'-{lines[2]}-5'"
    return best_bp, best_offset, align


# ──────────────────────────────────────────────────────────────────────
# Public API
# ──────────────────────────────────────────────────────────────────────

def detect_hairpin(seq: str, min_stem: int = 3, min_loop: int = 3, max_loop: int = 8) -> HairpinResult:
    """Detect the most stable hairpin a primer can form."""
    seq = seq.upper()
    n = len(seq)
    best = HairpinResult()

    for stem in range(min_stem, min(n // 2, 12) + 1):
        for start in range(n - 2 * stem - min_loop + 1):
            s1 = seq[start: start + stem]
            for loop_len in range(min_loop, min(max_loop + 1, n - start - 2 * stem + 1)):
                end_start = start + stem + loop_len
                if end_start + stem > n:
                    break
                s2 = seq[end_start: end_start + stem]
                rc_s2 = reverse_complement(s2)
                # Allow ≤1 mismatch for longer stems
                mismatches = sum(1 for a, b in zip(s1, rc_s2) if a != b)
                max_mm = 1 if stem >= 5 else 0
                if mismatches <= max_mm:
                    dg = _stacking_dg(s1) + 0.5 * mismatches  # mismatch destabilizes the stem
                    if dg < best.dg:   # more negative = more stable = worse
                        best = HairpinResult(
                            found=True,
                            stem_len=stem - mismatches,
                            loop_len=loop_len,
                            dg=dg,
                            stem_5p=s1,
                            stem_3p=s2,
                            position=start,
                        )
    return best


def detect_dimer(seq1: str, seq2: str = None, min_bp: int = 5) -> DimerResult:
    """Check dimer between two primers (or self-dimer if seq2 is None).

    Prioritises 3' end dimers (most problematic for extension).
    """
    seq1 = seq1.upper()
    if seq2 is None:
        seq2 = seq1
    seq2 = seq2.upper()
    rc2 = reverse_complement(seq2)

    # ── 3' end check (last 6 nt) ──
    tail_len = min(6, len(seq1), len(rc2))
    tail1 = seq1[-tail_len:]
    # Check tail1 against every position in rc2
    best_3p = 0
    for i in range(len(rc2) - tail_len + 1):
        run = 0
        longest = 0
        for j in range(tail_len):
            if tail1[j] == rc2[i + j]:
                run += 1
                longest=max(longest,run)
            else:run=0
        # Only a contiguous run reaching the physical 3′ end can extend.
        best_3p = max(best_3p, run)

    if best_3p >= min_bp:
        dg = _stacking_dg(tail1[:best_3p])
        align = f"  5'-...{tail1}-3'\n  3'-...{reverse_complement(tail1)}-5'"
        return DimerResult(found=True, bp_count=best_3p, dg=dg,
                           dtype="3_prime", align_str=align)

    # ── Internal dimer ──
    bp, offset, align = _find_best_alignment(seq1, rc2, min_bp)
    if bp >= min_bp:
        return DimerResult(found=True, bp_count=bp, dg=_stacking_dg(seq1[:bp]),
                           dtype="internal", align_str=align)

    return DimerResult()


def check_gc_clamp(seq: str) -> bool:
    """Return True if primer has a GC clamp (last 2 of 3 bases are G or C)."""
    tail = seq.upper()[-3:]
    gc_count = sum(1 for b in tail if b in "GC")
    return gc_count >= 2


def three_prime_stability(seq: str) -> float:
    """dG of last 5 bases — too negative means mispriming."""
    tail = seq.upper()[-5:]
    return _stacking_dg(tail)


def full_analysis(seq: str, seq2: str = None) -> SecondaryStructureReport:
    """Run complete secondary structure analysis on a primer."""
    return SecondaryStructureReport(
        hairpin=detect_hairpin(seq),
        self_dimer=detect_dimer(seq),
        cross_dimer=detect_dimer(seq, seq2) if seq2 else DimerResult(),
        gc_clamp=check_gc_clamp(seq),
        three_prime_stability=three_prime_stability(seq),
    )
