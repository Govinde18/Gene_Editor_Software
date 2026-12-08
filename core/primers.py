"""Primer model + persistence (.primers.json sidecar)."""

from __future__ import annotations
import json
import os
import re
from dataclasses import dataclass, field, asdict
from typing import Optional

COMPLEMENT = str.maketrans("ACGTNRYSWKMBDHVacgtnryswkmbdhv",
                           "TGCANYRSWMKVHDBtgcanyrswmkvhdb")


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


@dataclass
class Primer:
    name: str = "Primer"
    sequence: str = ""            # 5' -> 3' as ordered
    start: int = -1               # 0-based binding site start on the top strand
    end: int = -1                 # exclusive
    strand: int = 1               # 1 = anneals to bottom strand (reads on top), -1 = reverse
    description: str = ""
    tm: float = 0.0
    visible: bool = True
    color: Optional[str] = None

    # ------------------------------------------------------------------ #
    @property
    def length(self) -> int:
        return len(self.sequence)

    @property
    def is_bound(self) -> bool:
        return self.start >= 0 and self.end > self.start

    @property
    def gc(self) -> float:
        s = self.sequence.upper()
        if not s:
            return 0.0
        return (s.count("G") + s.count("C")) / len(s) * 100

    def compute_tm(self) -> float:
        try:
            from primer_design.tm_calculator import tm_nearest_neighbor
            self.tm = round(tm_nearest_neighbor(self.sequence.upper()), 1)
        except ValueError:
            self.tm = 0.0  # unavailable; ambiguity is not silently discarded
        return self.tm

    # ------------------------------------------------------------------ #
    def locate(self, template: str, circular: bool = False,
               min_3prime_match: int = 12) -> bool:
        """Locate the binding site on *template*.  Returns True if found.

        Exact matches are preferred; otherwise the 3' end (>= min_3prime_match)
        is used, which allows 5' tails (restriction sites, overlaps).
        """
        t = template.upper()
        p = self.sequence.upper()
        if not t or not p:
            return False
        search = t + (t[:len(p)] if circular else "")
        rc = reverse_complement(p)

        def _find(sub: str):
            i = search.find(sub)
            return i if 0 <= i < len(t) else -1

        # Forward exact
        i = _find(p)
        if i >= 0:
            self.start, self.end, self.strand = i, i + len(p), 1
            return True
        i = _find(rc)
        if i >= 0:
            self.start, self.end, self.strand = i, i + len(p), -1
            return True
        # 3'-anchored partial match (allows 5' tails)
        for k in range(len(p) - 1, min_3prime_match - 1, -1):
            tail = p[-k:]
            i = _find(tail)
            if i >= 0:
                self.start, self.end, self.strand = i, i + k, 1
                return True
            head = rc[:k]                       # rc of 3' tail
            i = _find(head)
            if i >= 0:
                self.start, self.end, self.strand = i, i + k, -1
                return True
        self.start = self.end = -1
        return False

    # ------------------------------------------------------------------ #
    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "Primer":
        return cls(
            name=d.get("name", "Primer"),
            sequence=re.sub(r"[^A-Za-z]", "", d.get("sequence", "")).upper(),
            start=int(d.get("start", -1)),
            end=int(d.get("end", -1)),
            strand=int(d.get("strand", 1)),
            description=d.get("description", ""),
            tm=float(d.get("tm", 0.0)),
            visible=bool(d.get("visible", True)),
            color=d.get("color"),
        )


# ---------------------------------------------------------------------- #
# Persistence
# ---------------------------------------------------------------------- #
def sidecar_path(file_path: str) -> str:
    return file_path + ".primers.json"


def app_data_dir() -> str:
    if os.name == "nt":
        base = os.environ.get("APPDATA", os.path.expanduser("~"))
    else:
        base = os.path.join(os.path.expanduser("~"), ".local", "share")
    d = os.path.join(base, "GovindeGeneEditor", "primers")
    return d


def fallback_path(file_path: str) -> str:
    import hashlib
    key = hashlib.sha1(os.path.abspath(file_path).encode("utf-8")).hexdigest()[:16]
    return os.path.join(app_data_dir(), f"{key}.primers.json")


def save_primers(file_path: str, primers: list[Primer]) -> str:
    """Save beside the file; fall back to the app-data dir if not writable."""
    payload = {"file": os.path.basename(file_path), "source_sha256": _source_hash(file_path),
               "primers": [p.to_dict() for p in primers]}
    for target in (sidecar_path(file_path), fallback_path(file_path)):
        try:
            os.makedirs(os.path.dirname(os.path.abspath(target)), exist_ok=True)
            with open(target, "w", encoding="utf-8") as fh:
                json.dump(payload, fh, indent=2)
            return target
        except OSError:
            continue
    return ""


def _source_hash(file_path):
    import hashlib
    digest=hashlib.sha256()
    try:
        with open(file_path,'rb') as source:
            for block in iter(lambda:source.read(1024*1024),b''):digest.update(block)
    except OSError:return None
    return digest.hexdigest()


def load_primer_sidecar(file_path):
    """Return records and whether display metadata matches this exact saved file."""
    for target in (sidecar_path(file_path), fallback_path(file_path)):
        if os.path.isfile(target):
            try:
                with open(target, "r", encoding="utf-8") as fh:
                    data = json.load(fh)
                records=[Primer.from_dict(d) for d in data.get("primers", [])]
                fingerprint=data.get('source_sha256')
                return records,bool(fingerprint and fingerprint==_source_hash(file_path))
            except (OSError, ValueError):
                continue
    return [],False


def load_primers(file_path: str) -> list[Primer]:
    return load_primer_sidecar(file_path)[0]
