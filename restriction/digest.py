"""Restriction digest simulation engine."""

from __future__ import annotations
import re
from collections import Counter
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Optional

from .enzyme_db import ENZYME_DB, pattern_to_regex, reverse_complement_pattern

COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


@dataclass
class CutSite:
    enzyme: str
    position: int          # start of recognition site on the top strand (0-based)
    cut_top: int           # top-strand cut position (0-based, cut is before this index)
    cut_bottom: int        # bottom-strand cut position in top-strand coordinates
    strand: int            # 1 = site read on top strand, -1 = on bottom strand
    recognition: str = ""

    @property
    def cut_position(self) -> int:
        return self.cut_top

    @property
    def overhang(self) -> str:
        info = ENZYME_DB.get(self.enzyme, {})
        return info.get("overhang", "blunt")

    @property
    def overhang_len(self) -> int:
        info = ENZYME_DB.get(self.enzyme, {})
        return abs(info["cut_fwd"] - info["cut_rev"]) if info else abs(self.cut_top - self.cut_bottom)


@dataclass
class Fragment:
    start: int             # top-strand start (0-based) of the double-stranded core
    end: int
    sequence: str
    left_enzyme: str = ""
    right_enzyme: str = ""
    left_overhang: str = ""    # single-stranded overhang sequence (5'->3' of top strand)
    right_overhang: str = ""
    left_type: str = "blunt"
    right_type: str = "blunt"

    @property
    def size(self) -> int:
        return len(self.sequence)


@dataclass
class DigestResult:
    enzymes: list[str]
    cut_sites: list[CutSite]
    fragments: list[Fragment]
    fragment_sizes: list[int]
    is_circular: bool
    unique_cutters: list[str] = field(default_factory=list)

    @property
    def n_cuts(self) -> int:
        return len(self.cut_sites)


@lru_cache(maxsize=2048)
def _compiled(pattern: str):
    return re.compile(f"(?=({pattern_to_regex(pattern)}))")


def find_sites(seq: str, enzyme: str, circular: bool = False, chemistry=None) -> list[CutSite]:
    """Find all cut sites for one enzyme in *seq* (both strands)."""
    info = ENZYME_DB.get(enzyme)
    if not info:
        return []
    seq = seq.upper()
    n = len(seq)
    if n == 0:
        return []
    pattern = info["pattern"]
    plen = len(pattern)
    cut_fwd, cut_rev = info["cut_fwd"], info["cut_rev"]

    # For circular sequences, extend to catch sites spanning the origin
    ext = max(plen, cut_fwd, cut_rev) + 2
    search = seq + seq[:ext] if circular else seq

    sites: dict[tuple[int, int], CutSite] = {}

    for m in _compiled(pattern).finditer(search):
        pos = m.start()
        if pos >= n:
            break
        top = pos + cut_fwd
        bot = pos + cut_rev
        if circular:
            top %= n
            bot %= n
        elif top < 0 or top > n or bot < 0 or bot > n:
            continue
        sites.setdefault((top, bot), CutSite(enzyme, pos, top, bot, 1, m.group(1)))

    if not info["palindromic"]:
        rc_pattern = reverse_complement_pattern(pattern)
        for m in _compiled(rc_pattern).finditer(search):
            pos = m.start()
            if pos >= n:
                break
            # Site read on bottom strand: cuts mirror across the site
            top = pos + plen - cut_rev
            bot = pos + plen - cut_fwd
            if circular:
                top %= n
                bot %= n
            elif top < 0 or top > n or bot < 0 or bot > n:
                continue
            sites.setdefault((top, bot), CutSite(enzyme, pos, top, bot, -1, m.group(1)))

    if chemistry:
        from core.chemistry import site_status
        if site_status(enzyme,chemistry)[0]=="blocked":return []
    return sorted(sites.values(), key=lambda s: (s.cut_top, s.enzyme))


def site_counts(seq: str, circular: bool = False,
                enzymes: Optional[list[str]] = None) -> dict[str, int]:
    """Number of cut sites for every enzyme (or a subset)."""
    names = enzymes if enzymes is not None else list(ENZYME_DB.keys())
    return {n: len(find_sites(seq, n, circular)) for n in names}


class RestrictionDigestEngine:
    def __init__(self, core_engine):
        self.core = core_engine

    # ------------------------------------------------------------------ #
    def _seq_and_topology(self, seq: Optional[str] = None):
        if seq is not None:
            return seq.upper(), False
        s = (self.core.seq_str or "").upper()
        circ = bool(self.core.sequence.is_circular) if self.core.sequence else False
        return s, circ

    def find_cut_sites(self, enzyme_names: list[str], seq: Optional[str] = None,
                       circular: Optional[bool] = None,chemistry=None) -> list[CutSite]:
        if seq is None and getattr(getattr(self.core,'sequence',None),'file_metadata',{}).get('strandedness')=='single':return []
        s, circ = self._seq_and_topology(seq)
        if circular is not None:
            circ = circular
        sites: list[CutSite] = []
        for name in enzyme_names:
            if chemistry is None and seq is None:chemistry=getattr(getattr(self.core,"sequence",None),"chemistry",None)
            sites.extend(find_sites(s, name, circ,chemistry))
        return sorted(sites, key=lambda x: (x.cut_top, x.enzyme))

    def digest(self, enzyme_names: list[str], seq: Optional[str] = None,
               circular: Optional[bool] = None,chemistry=None) -> DigestResult:
        if seq is None and getattr(getattr(self.core,'sequence',None),'file_metadata',{}).get('strandedness')=='single':raise ValueError('Restriction digestion requires double-stranded DNA. Prepare a double-stranded molecule first.')
        s, circ = self._seq_and_topology(seq)
        if circular is not None:
            circ = circular
        sites = self.find_cut_sites(enzyme_names, seq, circ,chemistry)

        enzyme_counts = Counter(x.enzyme for x in sites)
        unique_cutters = [e for e, c in enzyme_counts.items() if c == 1]

        fragments = self._cut(s, sites, circ)
        return DigestResult(
            enzymes=list(enzyme_names),
            cut_sites=sites,
            fragments=fragments,
            fragment_sizes=sorted([f.size for f in fragments], reverse=True),
            is_circular=circ,
            unique_cutters=unique_cutters,
        )

    # ------------------------------------------------------------------ #
    def _cut(self, seq: str, sites: list[CutSite], circular: bool) -> list[Fragment]:
        n = len(seq)
        if not sites:
            return [Fragment(0, n, seq)]
        # de-duplicate by top-strand cut position
        by_pos: dict[int, CutSite] = {}
        for s in sites:
            by_pos.setdefault(s.cut_top, s)
        cuts = sorted(by_pos.values(), key=lambda s: s.cut_top)
        frags: list[Fragment] = []

        def _make(left: Optional[CutSite], right: Optional[CutSite], a: int, b: int):
            if b > a or (b == a and not circular):
                core = seq[a:b]
            else:
                core = seq[a:] + seq[:b]      # wraps around the origin (or single cut)
            if not core and not circular:
                return
            f = Fragment(a, b, core)
            if left is not None:
                f.left_enzyme = left.enzyme
                f.left_type = left.overhang
                begin = left.cut_top if left.overhang == "5'" else left.cut_bottom
                f.left_overhang = (seq + seq)[begin:begin + left.overhang_len] if circular else seq[begin:begin + left.overhang_len]
            if right is not None:
                f.right_enzyme = right.enzyme
                f.right_type = right.overhang
                begin = right.cut_top if right.overhang == "5'" else right.cut_bottom
                f.right_overhang = (seq + seq)[begin:begin + right.overhang_len] if circular else seq[begin:begin + right.overhang_len]
            frags.append(f)

        if circular:
            for i, cut in enumerate(cuts):
                nxt = cuts[(i + 1) % len(cuts)]
                _make(cut, nxt, cut.cut_top, nxt.cut_top)
        else:
            prev: Optional[CutSite] = None
            prev_pos = 0
            for cut in cuts:
                _make(prev, cut, prev_pos, cut.cut_top)
                prev, prev_pos = cut, cut.cut_top
            _make(prev, None, prev_pos, n)
        return [f for f in frags if f.size > 0]

    # ------------------------------------------------------------------ #
    def double_digest(self, enzyme1: str, enzyme2: str) -> DigestResult:
        return self.digest([enzyme1, enzyme2])

    def all_site_counts(self) -> dict[str, int]:
        s, circ = self._seq_and_topology()
        return site_counts(s, circ)

    def find_unique_cutters(self, min_site_len: int = 0) -> list[str]:
        counts = self.all_site_counts()
        return sorted(n for n, c in counts.items()
                      if c == 1 and ENZYME_DB[n]["site_len"] >= min_site_len)

    def find_non_cutters(self) -> list[str]:
        counts = self.all_site_counts()
        return sorted(n for n, c in counts.items() if c == 0)
