"""Primer Design Engine."""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional
from .tm_calculator import tm_nearest_neighbor, tm_wallace, gc_content, tm_salt_adjusted
from .secondary_structure import (
    detect_hairpin, detect_dimer, check_gc_clamp,
    three_prime_stability, full_analysis, SecondaryStructureReport,
    HairpinResult, DimerResult,
)

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


@dataclass
class Primer:
    name: str
    sequence: str
    start: int = 0
    end: int = 0
    strand: int = 1       # 1=forward, -1=reverse
    tm_nn: float = 0.0
    tm_salt: float = 0.0
    gc: float = 0.0
    has_gc_clamp: bool = False
    hairpin: HairpinResult = field(default_factory=HairpinResult)
    self_dimer: DimerResult = field(default_factory=DimerResult)
    three_prime_dg: float = 0.0
    issues: list = field(default_factory=list)

    def __post_init__(self):
        seq = self.sequence.upper()
        self.tm_nn = tm_nearest_neighbor(seq)
        self.tm_salt = tm_salt_adjusted(seq)
        self.gc = gc_content(seq)
        self.has_gc_clamp = check_gc_clamp(seq)
        self.hairpin = detect_hairpin(seq)
        self.self_dimer = detect_dimer(seq)
        self.three_prime_dg = three_prime_stability(seq)
        self._validate()

    def _validate(self):
        self.issues = []
        if self.gc < 40:
            self.issues.append("Low GC (<40%)")
        if self.gc > 65:
            self.issues.append("High GC (>65%)")
        if not self.has_gc_clamp:
            self.issues.append("No GC clamp")
        if self.hairpin.found and self.hairpin.dg < -2.0:
            self.issues.append(f"Hairpin (stem={self.hairpin.stem_len}, dG={self.hairpin.dg:.1f})")
        if self.self_dimer.found and self.self_dimer.dg < -5.0:
            self.issues.append(f"Self-dimer ({self.self_dimer.bp_count} bp)")
        if len(self.sequence) < 18:
            self.issues.append("Too short (<18 nt)")
        if len(self.sequence) > 35:
            self.issues.append("Too long (>35 nt)")
        if self.three_prime_dg < -9.0:
            self.issues.append("3' end too stable (mispriming risk)")

    def report(self) -> str:
        lines = [
            f"Primer: {self.name}",
            f"Sequence: 5'-{self.sequence}-3'  ({len(self.sequence)} nt)",
            f"Tm (Nearest-Neighbor): {self.tm_nn:.1f} °C",
            f"Tm (Salt-adjusted):    {self.tm_salt:.1f} °C",
            f"GC content: {self.gc:.1f}%",
            f"GC clamp: {'Yes' if self.has_gc_clamp else 'No'}",
            f"3' dG: {self.three_prime_dg:.1f} kcal/mol",
            f"Hairpin: {self.hairpin.summary()}",
            f"Self-dimer: {self.self_dimer.summary()}",
        ]
        if self.issues:
            lines.append(f"Issues: {'; '.join(self.issues)}")
        else:
            lines.append("Issues: None — primer looks good")
        return "\n".join(lines)


@dataclass
class PrimerPair:
    forward: Primer
    reverse: Primer
    amplicon_size: int = 0
    tm_diff: float = 0.0
    cross_dimer: DimerResult = field(default_factory=DimerResult)
    issues: list = field(default_factory=list)

    def __post_init__(self):
        self.tm_diff = abs(self.forward.tm_nn - self.reverse.tm_nn)
        self.cross_dimer = detect_dimer(self.forward.sequence, self.reverse.sequence)
        self._validate()

    def _validate(self):
        self.issues = list(self.forward.issues) + list(self.reverse.issues)
        if self.tm_diff > 5:
            self.issues.append(f"Tm mismatch ({self.tm_diff:.1f} °C)")
        if self.cross_dimer.found and self.cross_dimer.dg < -5.0:
            self.issues.append(f"Cross-dimer ({self.cross_dimer.bp_count} bp)")


class PrimerDesignEngine:
    """Design primers for a given sequence region."""

    def __init__(self, core_engine):
        self.core = core_engine

    def design_primers(
        self,
        target_start: int,
        target_end: int,
        min_len: int = 18,
        max_len: int = 28,
        optimal_tm: float = 60.0,
        search_window: int = 150,
        max_results: int = 5,
    ) -> list[PrimerPair]:
        """Return top primer pairs flanking [target_start, target_end).

        Searches upstream/downstream windows and ranks by Tm proximity + quality.
        """
        seq = self.core.seq_str
        if not seq or target_start >= target_end:
            return []

        candidates_f = self._find_candidates(
            seq, max(0, target_start - search_window), target_start,
            min_len, max_len, strand=1, optimal_tm=optimal_tm,
        )
        candidates_r = self._find_candidates(
            seq, target_end, min(len(seq), target_end + search_window),
            min_len, max_len, strand=-1, optimal_tm=optimal_tm,
        )

        # Take top-N by Tm proximity, then pair them
        candidates_f.sort(key=lambda p: self._score(p, optimal_tm))
        candidates_r.sort(key=lambda p: self._score(p, optimal_tm))

        pairs = []
        for fwd in candidates_f[:15]:
            for rev in candidates_r[:15]:
                amplicon = rev.end - fwd.start
                if amplicon <= 0 or amplicon > 10000:
                    continue
                pair = PrimerPair(forward=fwd, reverse=rev, amplicon_size=amplicon)
                pairs.append(pair)

        pairs.sort(key=lambda p: (len(p.issues), p.tm_diff, abs(p.forward.tm_nn - optimal_tm)))
        return pairs[:max_results]

    def _find_candidates(self, seq, region_start, region_end,
                         min_len, max_len, strand, optimal_tm) -> list[Primer]:
        candidates = []
        step = max(1, (region_end - region_start) // 60)  # don't test every position
        for start in range(region_start, region_end, step):
            for length in range(min_len, max_len + 1, 2):  # step by 2 to reduce combos
                end = start + length
                if end > region_end or end > len(seq):
                    break
                sub = seq[start:end].upper()
                if set(sub) - set("ACGT"):
                    continue
                if strand == -1:
                    sub = _rc(sub)
                p = Primer(
                    name=f"{'F' if strand == 1 else 'R'}_{start + 1}",
                    sequence=sub,
                    start=start,
                    end=end,
                    strand=strand,
                )
                candidates.append(p)
        return candidates

    def _score(self, p: Primer, optimal_tm: float) -> float:
        return abs(p.tm_nn - optimal_tm) + len(p.issues) * 5

    def analyze_primer(self, sequence: str, name: str = "Custom") -> Primer:
        return Primer(name=name, sequence=sequence.upper())

    def analyze_pair(self, fwd_seq: str, rev_seq: str) -> PrimerPair:
        fwd = Primer(name="Forward", sequence=fwd_seq.upper())
        rev = Primer(name="Reverse", sequence=rev_seq.upper())
        return PrimerPair(forward=fwd, reverse=rev)

    def find_binding_site(self, primer_seq: str) -> Optional[tuple[int, int, int]]:
        """Find where a primer binds on the loaded sequence.
        Returns (start, end, strand) or None.
        """
        seq = self.core.seq_str.upper()
        if not seq:
            return None
        ps = primer_seq.upper()
        pos = seq.find(ps)
        if pos >= 0:
            return pos, pos + len(ps), 1
        rc_ps = _rc(ps)
        pos = seq.find(rc_ps)
        if pos >= 0:
            return pos, pos + len(rc_ps), -1
        return None

    def predict_amplicon(self, fwd_seq: str, rev_seq: str) -> Optional[tuple[int, int]]:
        """Find the amplicon boundaries on the loaded sequence."""
        seq = self.core.seq_str.upper()
        if not seq:
            return None
        fwd_pos = seq.find(fwd_seq.upper())
        rev_rc = _rc(rev_seq)
        rev_pos = seq.find(rev_rc)
        if fwd_pos >= 0 and rev_pos >= 0 and fwd_pos < rev_pos:
            return fwd_pos, rev_pos + len(rev_rc)
        return None

    def design_primer_for_tm(self, seq: str, start: int, strand: int = 1,
                              target_tm: float = 60.0, min_len: int = 18,
                              max_len: int = 32) -> Optional[Primer]:
        """Design a single primer starting at `start` to achieve target Tm."""
        full = seq.upper()
        best = None
        best_diff = 999.0
        for length in range(min_len, max_len + 1):
            end = start + length
            if end > len(full):
                break
            sub = full[start:end]
            if strand == -1:
                sub = _rc(sub)
            tm = tm_nearest_neighbor(sub)
            diff = abs(tm - target_tm)
            if diff < best_diff:
                best_diff = diff
                best = Primer(name=f"primer_{start + 1}", sequence=sub,
                              start=start, end=end, strand=strand)
        return best
