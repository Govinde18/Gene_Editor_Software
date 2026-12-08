"""Overlap-primer planning for an In-Fusion-style construct simulation.

This is a sequence-level homology model. It does not model enzyme kinetics,
end-repair chemistry, reaction conditions or experimental efficiency.
"""

from __future__ import annotations

from dataclasses import dataclass,field

from cloning.gibson_plan import plan_gibson
from core.sequence import Sequence


@dataclass
class InFusionPlan:
    product: Sequence
    primers: list
    junctions: list
    pcr_products: list
    warnings: list
    overlap: int
    annotation_counts: dict = field(default_factory=dict)

    def report(self) -> str:
        lines = [
            f"In-Fusion homology plan — {len(self.product):,} bp circular",
            "Computational model: one exact terminal homology region is designed at each junction.",
            f"Configured homology tail per insert primer: {self.overlap} bp.",
            f"Vector/insert junctions use one tail; insert/insert junctions combine adjacent tails ({2 * self.overlap} bp total).",
            "Review primer annealing segments and every vector/insert fusion point before using this design.",
            "This sequence model does not predict reaction yield or experimental success.",
            "",
            "Predicted fusion boundaries:",
        ]
        lines.extend(f"{left} → {right}: {len(sequence)} bp ({sequence})"
                     for left, right, sequence in self.junctions)
        lines.extend([
            "",
            "Insert PCR primers (5′→3′):",
        ])
        for primer in self.primers:
            lines.extend([
                f"{primer.name}: {primer.sequence}",
                f"  Annealing Tm {primer.tm_annealing:.1f} °C; homology tail {len(primer.overlap_region)} nt",
            ])
        from core.cloning_annotations import annotation_summary
        lines.extend(['',*annotation_summary(self.annotation_counts)])
        if self.warnings:
            lines.extend(["", "Review:"] + self.warnings)
        return "\n".join(lines)


def plan_in_fusion(vector: Sequence, inserts: list[tuple[str, str]], start: int,
                   end: int | None = None, overlap: int = 15,
                   target_tm: float = 60, min_anneal: int = 18,
                   max_anneal: int = 30) -> InFusionPlan:
    """Plan an exact-homology circular product from a vector and ordered inserts.

    The vector and insert coordinates follow the same explicit convention as
    the existing cloning panel. Primer tails are derived from the adjacent
    sequence ends. The product sequence is the vector backbone plus each insert
    once; primer tails are not duplicated in the simulated construct.
    """
    if not 15 <= overlap <= 60:
        raise ValueError("In-Fusion homology tails must be 15–60 bp in this planner.")
    plan = plan_gibson(vector, inserts, start, end, overlap, target_tm, min_anneal, max_anneal)
    plan.product.name = f"{vector.name}_InFusion"
    plan.product.description = "Circular product from an In-Fusion homology assembly plan"
    result = InFusionPlan(plan.product, plan.primers, plan.junctions,
                          plan.pcr_products, plan.warnings, overlap,dict(plan.annotation_counts))
    result.product.comments = result.report()
    return result
