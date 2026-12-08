"""Traditional restriction-enzyme cloning simulation."""

from __future__ import annotations
from dataclasses import dataclass, field
from restriction.digest import RestrictionDigestEngine, CutSite
from restriction.enzyme_db import ENZYME_DB

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


@dataclass
class CloningResult:
    success: bool
    product_sequence: str
    product_length: int = 0
    vector_backbone: str = ""
    insert_fragment: str = ""
    enzyme_sites: list[str] = field(default_factory=list)
    orientation: str = ""      # 'forward' | 'reverse' | 'unknown'
    issues: list[str] = field(default_factory=list)

    def report(self) -> str:
        lines = [f"RE Cloning — {'SUCCESS' if self.success else 'FAILED'}"]
        lines.append(f"Product: {self.product_length:,} bp")
        lines.append(f"Backbone: {len(self.vector_backbone):,} bp")
        lines.append(f"Insert: {len(self.insert_fragment):,} bp")
        lines.append(f"Enzymes: {', '.join(self.enzyme_sites)}")
        if self.orientation:
            lines.append(f"Selected orientation: {self.orientation}")
        if self.issues:
            lines.append("\nNotes:")
            for i in self.issues:
                lines.append(f"  - {i}")
        return "\n".join(lines)


class _SeqWrapper:
    """Minimal core-engine duck-type for RestrictionDigestEngine."""
    def __init__(self, seq: str, circular: bool = False):
        self._seq = seq.upper()
        self._circular = circular

    @property
    def seq_str(self) -> str:
        return self._seq

    @property
    def sequence(self):
        c = self._circular
        class _S:
            is_circular = c
        return _S()


class RestrictionCloning:
    def __init__(self, core_engine=None):
        self.core = core_engine

    def fragment_choices(self, sequence, circular, enzymes):
        from cloning.restriction_plan import digest_choices
        return digest_choices(sequence.upper(), circular, enzymes)

    def simulate(self, vector_seq, insert_seq, enzymes, vector_circular=True,
                 *, backbone_index=None, insert_index=None, orientation="Forward"):
        """Ligate explicitly chosen digest fragments; never guess a backbone."""
        from cloning.restriction_plan import digest_choices, selected_product
        from core.sequence import Sequence
        try:
            if not enzymes or any(e not in ENZYME_DB for e in enzymes):
                raise ValueError("Choose supported restriction enzymes")
            vector=Sequence(name="Vector",seq=vector_seq.upper(),topology="circular" if vector_circular else "linear")
            backbones=digest_choices(vector.seq,vector_circular,enzymes)
            inserts=digest_choices(insert_seq.upper(),False,enzymes)
            if backbone_index is None or insert_index is None:
                raise ValueError(f"Select explicit backbone_index and insert_index from fragment_choices ({len(backbones)} backbone and {len(inserts)} insert fragments)")
            if not 0<=backbone_index<len(backbones) or not 0<=insert_index<len(inserts):
                raise ValueError("Selected fragment index is out of range")
            v,i=backbones[backbone_index],inserts[insert_index]
            product,report=selected_product(vector,v,i,orientation)
            return CloningResult(True,product.seq,len(product),v.sequence,
                                 product.seq[len(v.sequence):],enzymes,orientation,[report])
        except ValueError as exc:
            return CloningResult(False,"",issues=[str(exc)])
