"""Sequence model: handles both circular and linear DNA sequences."""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional
import re


COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHVacgtnryswkmbdhv",
                           "TGCANYRSWMKVHDBtgcanyrswmkvhdb")

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
    "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
    "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
}


def iupac_to_regex(pattern: str) -> str:
    return "".join(IUPAC.get(ch, re.escape(ch)) for ch in pattern.upper())


def normalize_dna(text: str) -> str:
    """Accept whitespace and DNA ambiguity codes; reject silent data loss."""
    result = "".join(text.split()).upper()
    invalid = set(result) - set(IUPAC)
    if invalid:
        raise ValueError("Invalid DNA characters: " + ", ".join(sorted(invalid)))
    return result


def clean_sequence(text: str) -> str:
    """Keep only nucleotide letters (IUPAC), uppercase."""
    return re.sub(r"[^ACGTNRYSWKMBDHVU]", "", text.upper()).replace("U", "T")


@dataclass
class Sequence:
    name: str = "Untitled"
    seq: str = ""
    topology: str = "circular"   # 'circular' | 'linear'
    description: str = ""
    features: list = field(default_factory=list)   # list[Feature]
    comments: str = ""
    source: str = ""             # organism / source annotation
    primers: list = field(default_factory=list)    # list[core.primers.Primer]
    dna_colors: list = field(default_factory=list)
    history_colors: list = field(default_factory=list)  # surviving locally edited bases
    hybridization: dict = field(default_factory=lambda: {"min_match":12,"min_tm":0.0})
    chemistry: dict = field(default_factory=dict)
    file_metadata: dict = field(default_factory=dict)
    workspace: dict = field(default_factory=dict)

    # ------------------------------------------------------------------ #
    # Basic properties
    # ------------------------------------------------------------------ #
    def __len__(self) -> int:
        return len(self.seq)

    def __repr__(self) -> str:
        topo = "circular" if self.is_circular else "linear"
        return f"<Sequence '{self.name}' len={len(self)} {topo}>"

    @property
    def is_circular(self) -> bool:
        return self.topology.lower() == "circular"

    @property
    def gc_content(self) -> float:
        s = self.seq.upper()
        gc = s.count("G") + s.count("C")
        return (gc / len(s) * 100) if s else 0.0

    # ------------------------------------------------------------------ #
    # Sequence operations
    # ------------------------------------------------------------------ #
    def complement(self) -> str:
        return self.seq.translate(COMPLEMENT)

    def reverse_complement(self) -> str:
        return self.complement()[::-1]

    def subsequence(self, start: int, end: int, strand: int = 1) -> str:
        """Return subsequence [start, end).  Handles circular wrap-around."""
        if not self.is_circular or start <= end:
            sub = self.seq[start:end]
        else:
            sub = self.seq[start:] + self.seq[:end]
        if strand == -1:
            sub = sub.translate(COMPLEMENT)[::-1]
        return sub

    def find_pattern(self, pattern: str, both_strands: bool = False) -> list[tuple[int, int, int]]:
        """Return (start, end, strand) matches of an IUPAC pattern."""
        pattern = normalize_dna(pattern)
        if not pattern or len(pattern) > len(self.seq):
            return []
        regex = iupac_to_regex(pattern)
        s = self.seq.upper()
        n = len(s)
        matches = []
        search = s + (s[:len(pattern) - 1] if self.is_circular and n else "")
        for m in re.finditer(f"(?=({regex}))", search):
            if m.start() < n:
                matches.append((m.start(), m.start() + len(pattern), 1))
        if both_strands:
            rc_pat = pattern.upper().translate(COMPLEMENT)[::-1]
            if rc_pat != pattern.upper():
                regex_rc = iupac_to_regex(rc_pat)
                for m in re.finditer(f"(?=({regex_rc}))", search):
                    if m.start() < n:
                        matches.append((m.start(), m.start() + len(pattern), -1))
        return sorted(matches)

    # ------------------------------------------------------------------ #
    # Editing (in place, with feature and primer coordinate maintenance)
    # ------------------------------------------------------------------ #
    def insert_bases(self, pos: int, insert_seq: str):
        insert_seq = normalize_dna(insert_seq)
        if not insert_seq:
            return
        pos = max(0, min(pos, len(self.seq)))
        n = len(insert_seq)
        if n:self._invalidate_preparation()
        from .display_annotations import shift_regions
        self.dna_colors=shift_regions(self.dna_colors,pos,pos,n)
        self.history_colors=shift_regions(self.history_colors,pos,pos,n)
        self.history_colors.append(dict(start=pos,end=pos+n,strand=0,color="#d78b38"))
        self.seq = self.seq[:pos] + insert_seq + self.seq[pos:]
        self.features = [f.shift_for_insert(pos, n) for f in self.features]
        for p in self.primers:
            if p.is_bound:
                if pos <= p.start:
                    p.start += n
                    p.end += n
                elif pos < p.end:
                    p.end += n

    def delete_bases(self, start: int, end: int) -> str:
        start = max(0, min(start, len(self.seq)))
        end = max(start, min(end, len(self.seq)))
        removed = self.seq[start:end]
        if not removed:
            return ""
        self._invalidate_preparation()
        from .display_annotations import shift_regions
        self.dna_colors=shift_regions(self.dna_colors,start,end,0)
        self.history_colors=shift_regions(self.history_colors,start,end,0)
        self.seq = self.seq[:start] + self.seq[end:]
        new_feats = []
        for f in self.features:
            nf = f.shift_for_delete(start, end)
            if nf is not None:
                new_feats.append(nf)
        self.features = new_feats
        n = end - start
        for p in self.primers:
            if p.is_bound:
                if end <= p.start:
                    p.start -= n
                    p.end -= n
                elif start >= p.end:
                    pass
                elif start <= p.start and end >= p.end:
                    p.start = p.end = -1
                else:
                    # partial overlap: shrink conservatively
                    p.start = min(p.start, start)
                    p.end = max(start, p.end - n)
        return removed

    def _invalidate_preparation(self):
        self.workspace={}
        if self.chemistry:
            from .chemistry import default_chemistry
            self.chemistry=default_chemistry()
        for f in self.features:
            if "transl_except" in f.qualifiers or "ribosomal_slippage" in f.qualifiers or "ribosomal slippage" in str(f.qualifiers.get("exception","")).lower():
                f.qualifiers["gge_translation_review"]="DNA edited; review exception coordinates before translation"

    def insert(self, pos: int, insert_seq: str) -> "Sequence":
        """Non-destructive insert (returns a new Sequence)."""
        s = self.clone()
        s.insert_bases(pos, insert_seq)
        return s

    def delete(self, start: int, end: int) -> "Sequence":
        s = self.clone()
        s.delete_bases(start, end)
        return s

    def clone(self) -> "Sequence":
        from .primers import Primer
        from copy import deepcopy
        return Sequence(
            name=self.name,
            seq=self.seq,
            topology=self.topology,
            description=self.description,
            features=[f.copy() for f in self.features],
            comments=self.comments,
            source=self.source,
            primers=[Primer.from_dict(p.to_dict()) for p in self.primers],
            dna_colors=deepcopy(self.dna_colors),history_colors=deepcopy(self.history_colors),
            hybridization=deepcopy(self.hybridization),
            chemistry=deepcopy(self.chemistry),
            file_metadata=deepcopy(self.file_metadata),workspace=deepcopy(self.workspace),
        )

    # ------------------------------------------------------------------ #
    @property
    def display_features(self):
        """Draw each compound segment, retaining the original feature for edits."""
        result = []
        for feature in self.features:
            if not feature.parts:
                result.append(feature)
            else:
                for start, end in feature.parts:
                    segment = feature.copy(start=start, end=end, parts=[])
                    segment._original = feature
                    result.append(segment)
        return result

    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "seq": self.seq,
            "topology": self.topology,
            "description": self.description,
            "comments": self.comments,
            "source": self.source,
            "features": [f.to_dict() for f in self.features],
            "primers": [p.to_dict() for p in self.primers],
            "dna_colors": self.dna_colors,"history_colors": self.history_colors,
            "hybridization":self.hybridization,
            "chemistry":self.chemistry,
            "file_metadata":self.file_metadata,"workspace":self.workspace,
        }

    @classmethod
    def from_dict(cls, d: dict) -> "Sequence":
        from .features import Feature
        from .primers import Primer
        seq = cls(
            name=d.get("name", ""),
            seq=d.get("seq", ""),
            topology=d.get("topology", "circular"),
            description=d.get("description", ""),
            comments=d.get("comments", ""),
            source=d.get("source", ""),
        )
        seq.features = [Feature.from_dict(f) for f in d.get("features", [])]
        seq.primers = [Primer.from_dict(p) for p in d.get("primers", [])]
        from copy import deepcopy
        from .display_annotations import validate_regions
        seq.dna_colors=validate_regions(d.get("dna_colors",[]),len(seq))
        seq.history_colors=validate_regions(d.get("history_colors",[]),len(seq))
        from .chemistry import validate_chemistry
        chemistry=d.get("chemistry",{})
        seq.chemistry=validate_chemistry(chemistry) if chemistry else {}
        from .compatibility import validate_metadata
        from .workspace_state import validate_workspace
        seq.file_metadata=deepcopy(validate_metadata(d.get('file_metadata',{})))
        seq.workspace=deepcopy(validate_workspace(d.get('workspace',{}),seq.seq))
        seq.hybridization=deepcopy(d.get("hybridization",{"min_match":12,"min_tm":0.0}))
        settings=seq.hybridization
        if (not isinstance(settings,dict) or type(settings.get("min_match",12)) is not int
                or not 1<=settings.get("min_match",12)<=100
                or not isinstance(settings.get("min_tm",0),(int,float))
                or not -50<=settings.get("min_tm",0)<=100
                or type(settings.get("min_5prime",15)) is not int
                or not 1<=settings.get("min_5prime",15)<=100):
            raise ValueError("Invalid primer hybridization parameters")
        return seq
