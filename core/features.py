"""Feature model for sequence annotations."""

from __future__ import annotations
from dataclasses import dataclass, field
from typing import Optional


# Colours used in the map widget (by feature type)
FEATURE_COLORS = {
    "gene":             "#4A90D9",
    "CDS":              "#E87722",
    "promoter":         "#2ECC71",
    "terminator":       "#E74C3C",
    "rep_origin":       "#9B59B6",
    "primer_bind":      "#F39C12",
    "misc_feature":     "#95A5A6",
    "RBS":              "#1ABC9C",
    "sig_peptide":      "#D35400",
    "transit_peptide":  "#C0392B",
    "mat_peptide":      "#8E44AD",
    "ncRNA":            "#16A085",
    "misc_RNA":         "#27AE60",
    "regulatory":       "#2980B9",
    "LTR":              "#7F8C8D",
    "repeat_region":    "#BDC3C7",
    "mobile_element":   "#F1C40F",
    "protein_bind":     "#3F7CAC",
    "enhancer":         "#5DADE2",
    "polyA_signal":     "#AF7AC5",
    "intron":           "#B2BABB",
    "exon":             "#F5B041",
    "oriT":             "#A569BD",
    "default":          "#7F8C8D",
}


@dataclass
class Feature:
    name: str = ""
    type: str = "misc_feature"
    start: int = 0        # 0-based, inclusive
    end: int = 0          # 0-based, exclusive
    strand: int = 1       # 1 or -1
    qualifiers: dict = field(default_factory=dict)
    color: Optional[str] = None
    visible: bool = True
    notes: str = ""
    parts: list = field(default_factory=list)  # compound [start, end] segments

    def __post_init__(self):
        if self.color is None:
            self.color = FEATURE_COLORS.get(self.type, FEATURE_COLORS["default"])

    # ------------------------------------------------------------------ #
    @property
    def length(self) -> int:
        return sum(b - a for a, b in self.parts) if self.parts else self.end - self.start

    @property
    def label(self) -> str:
        return self.name or self.qualifiers.get("gene", self.qualifiers.get("product", self.type))

    def overlaps(self, start: int, end: int) -> bool:
        return any(a < end and b > start for a, b in (self.parts or [(self.start, self.end)]))

    def contains(self, pos: int) -> bool:
        return any(a <= pos < b for a, b in (self.parts or [(self.start, self.end)]))

    def copy(self, **overrides) -> "Feature":
        d = self.to_dict()
        from copy import deepcopy
        d["qualifiers"] = deepcopy(self.qualifiers)
        d["parts"] = deepcopy(self.parts)
        d.update(overrides)
        return Feature.from_dict(d)

    def shift(self, offset: int, seq_len: int) -> "Feature":
        new_start = (self.start + offset) % seq_len
        new_end = (self.end + offset) % seq_len
        return self.copy(start=new_start, end=new_end)

    # ------------------------------------------------------------------ #
    # Coordinate maintenance during editing
    # ------------------------------------------------------------------ #
    def shift_for_insert(self, pos: int, n: int) -> "Feature":
        """Return a copy adjusted for *n* bases inserted before index *pos*.

        - Insert before the feature  -> whole feature moves right.
        - Insert strictly inside      -> feature grows.
        - Insert at or after the end  -> unchanged.
        """
        if self.parts:
            parts = [self.copy(parts=[], start=a, end=b).shift_for_insert(pos, n) for a, b in self.parts]
            return self.copy(parts=[[f.start, f.end] for f in parts],
                             start=min(f.start for f in parts), end=max(f.end for f in parts))
        if n <= 0:
            return self.copy()
        if pos <= self.start:
            return self.copy(start=self.start + n, end=self.end + n)
        if pos < self.end:
            return self.copy(end=self.end + n)
        return self.copy()

    def shift_for_delete(self, start: int, end: int) -> Optional["Feature"]:
        """Return a copy adjusted for deletion of [start, end).

        Returns None if the feature is entirely removed by the deletion.
        """
        if self.parts:
            parts = [self.copy(parts=[], start=a, end=b).shift_for_delete(start, end) for a, b in self.parts]
            parts = [f for f in parts if f is not None]
            if not parts: return None
            return self.copy(parts=[[f.start, f.end] for f in parts],
                             start=min(f.start for f in parts), end=max(f.end for f in parts))
        n = end - start
        if n <= 0:
            return self.copy()
        # Deletion entirely after the feature
        if start >= self.end:
            return self.copy()
        # Deletion entirely before the feature
        if end <= self.start:
            return self.copy(start=self.start - n, end=self.end - n)
        # Deletion covers whole feature
        if start <= self.start and end >= self.end:
            return None
        # Overlap cases
        new_start = self.start
        new_end = self.end
        if start < self.start:
            # Deletion chops the head of the feature
            new_start = start
            new_end = self.end - n
        elif end > self.end:
            # Deletion chops the tail
            new_end = start
        else:
            # Deletion strictly inside
            new_end = self.end - n
        if new_end <= new_start:
            return None
        return self.copy(start=new_start, end=new_end)

    # ------------------------------------------------------------------ #
    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "type": self.type,
            "start": self.start,
            "end": self.end,
            "strand": self.strand,
            "qualifiers": self.qualifiers,
            "color": self.color,
            "visible": self.visible,
            "notes": self.notes,
            "parts": self.parts,
        }

    @classmethod
    def from_dict(cls, d: dict) -> "Feature":
        return cls(
            name=d.get("name", ""),
            type=d.get("type", "misc_feature"),
            start=d.get("start", 0),
            end=d.get("end", 0),
            strand=d.get("strand", 1),
            qualifiers=d.get("qualifiers", {}) or {},
            color=d.get("color"),
            visible=d.get("visible", True),
            notes=d.get("notes", ""),
            parts=d.get("parts", []),
        )
