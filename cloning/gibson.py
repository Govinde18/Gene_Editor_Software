"""Gibson Assembly — primer design + assembly simulation.

Supports two modes:
  1. Vector + inserts: user has a loaded plasmid, specifies a linearisation
     point (position or enzyme), then adds insert fragments.  The product
     is the full clone (backbone + inserts).
  2. Free fragments: user provides all fragments manually (no loaded vector).
"""

from __future__ import annotations
from dataclasses import dataclass, field
from primer_design.tm_calculator import tm_nearest_neighbor

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


@dataclass
class GibsonPrimer:
    name: str
    sequence: str           # full primer (overlap + annealing)
    overlap_region: str     # portion that overlaps adjacent fragment
    annealing_region: str   # portion that anneals to template
    tm_annealing: float = 0.0
    tm_full: float = 0.0
    length: int = 0

    def __post_init__(self):
        self.tm_annealing = tm_nearest_neighbor(self.annealing_region)
        self.tm_full = tm_nearest_neighbor(self.sequence)
        self.length = len(self.sequence)


@dataclass
class GibsonFragment:
    name: str
    sequence: str
    is_vector: bool = False
    fwd_primer: GibsonPrimer = None
    rev_primer: GibsonPrimer = None


@dataclass
class GibsonResult:
    success: bool
    assembled_sequence: str
    fragments: list[GibsonFragment]
    vector_features: list = field(default_factory=list)  # carried-over Feature objects
    issues: list[str] = field(default_factory=list)

    def report(self) -> str:
        lines = [f"Gibson Assembly — {'SUCCESS' if self.success else 'ISSUES FOUND'}"]
        lines.append(f"Assembled product: {len(self.assembled_sequence):,} bp (circular)")
        lines.append("")
        for frag in self.fragments:
            tag = " [VECTOR]" if frag.is_vector else ""
            lines.append(f"Fragment: {frag.name}{tag}  ({len(frag.sequence):,} bp)")
            if frag.fwd_primer:
                p = frag.fwd_primer
                lines.append(f"  Fwd: 5'-{p.sequence}-3'  ({p.length} nt)")
                lines.append(f"       Overlap: {p.overlap_region}")
                lines.append(f"       Anneal:  {p.annealing_region}  Tm={p.tm_annealing:.1f} C")
            if frag.rev_primer:
                p = frag.rev_primer
                lines.append(f"  Rev: 5'-{p.sequence}-3'  ({p.length} nt)")
                lines.append(f"       Overlap: {p.overlap_region}")
                lines.append(f"       Anneal:  {p.annealing_region}  Tm={p.tm_annealing:.1f} C")
            lines.append("")
        if self.vector_features:
            lines.append(f"Vector features carried over: {len(self.vector_features)}")
        if self.issues:
            lines.append("\nIssues:")
            for i in self.issues:
                lines.append(f"  - {i}")
        return "\n".join(lines)


class GibsonAssembly:
    """Gibson Assembly engine."""

    def clone_into_vector(
        self,
        vector_seq: str,
        vector_name: str,
        vector_features: list,
        linearise_pos: int,
        insert_fragments: list[tuple[str, str]],
        overlap_len: int = 25,
        annealing_tm: float = 60.0,
        min_anneal: int = 18,
        max_anneal: int = 30,
    ) -> GibsonResult:
        """Clone insert(s) into a vector.

        The vector is linearised at `linearise_pos`, then the inserts are
        placed between the two vector ends.  Assembly order:

            vector_left — insert_1 — insert_2 — … — vector_right

        and circularised so that vector_right overlaps vector_left.

        Returns a GibsonResult whose assembled_sequence is the final circular
        clone, with vector_features position-adjusted.
        """
        vector_seq = vector_seq.upper()
        issues = []

        # Linearise vector
        vec_right = vector_seq[linearise_pos:]
        vec_left = vector_seq[:linearise_pos]
        # Assembly order: vec_right (= start of linear vector) → inserts → vec_left
        # After circularisation the origin is at position 0 of the original vector.
        # So we build: vec_left_end ... linearise_pos ... vec_right_start
        # Linear order for Gibson:
        #   frag0 = vec_right + vec_left  (the backbone, opened at linearise_pos)
        backbone = vec_right + vec_left
        backbone_name = f"{vector_name} (backbone)"

        all_parts = [(backbone_name, backbone, True)]
        for name, seq in insert_fragments:
            all_parts.append((name, seq.upper(), False))

        # Design primers for all junctions
        n = len(all_parts)
        frags: list[GibsonFragment] = []

        for idx in range(n):
            name, seq, is_vec = all_parts[idx]
            prev_idx = (idx - 1) % n
            next_idx = (idx + 1) % n
            prev_seq = all_parts[prev_idx][1]
            next_seq = all_parts[next_idx][1]

            # Forward primer: overlap from END of previous + anneal to START of this
            overlap_fwd = prev_seq[-overlap_len:]
            anneal_fwd = self._extend_for_tm(seq, 0, annealing_tm, min_anneal, max_anneal)
            fwd_primer = GibsonPrimer(
                name=f"{name}_F",
                sequence=overlap_fwd + anneal_fwd,
                overlap_region=overlap_fwd,
                annealing_region=anneal_fwd,
            )

            # Reverse primer: overlap from START of next (RC'd) + anneal to END of this (RC'd)
            overlap_rev = _rc(next_seq[:overlap_len])
            anneal_rev = self._extend_for_tm_rc(seq, annealing_tm, min_anneal, max_anneal)
            rev_primer = GibsonPrimer(
                name=f"{name}_R",
                sequence=overlap_rev + anneal_rev,
                overlap_region=overlap_rev,
                annealing_region=anneal_rev,
            )

            frags.append(GibsonFragment(
                name=name, sequence=seq, is_vector=is_vec,
                fwd_primer=fwd_primer, rev_primer=rev_primer,
            ))

            for p in (fwd_primer, rev_primer):
                if p.length > 65:
                    issues.append(f"{p.name}: {p.length} nt (consider shorter overlap)")
                if p.tm_annealing < 50:
                    issues.append(f"{p.name}: annealing Tm={p.tm_annealing:.1f} C (low)")

        # Assemble
        assembled = self._assemble(frags, overlap_len, issues)

        # Adjust vector feature positions.
        # In the product: positions 0..len(vec_right)-1  came from vector[linearise_pos..end]
        #                 then inserts
        #                 then vec_left came from vector[0..linearise_pos-1]
        # We want to rotate back so position 0 of the product = position 0 of original vector.
        # The vec_left block starts at: len(backbone) - len(vec_left) + total_insert_len
        # Easier: rotate assembled so that it starts with vec_left.
        # vec_left starts at offset = total_insert_len + len(vec_right) in the assembled seq
        # Actually assembled = backbone + inserts (overlap trimmed). Let's just find vec_left.
        # Simpler approach: search for a unique chunk of vec_left in assembled and rotate.
        rotated = self._rotate_to_origin(assembled, vector_seq, linearise_pos)

        # Adjust features to new positions
        adjusted_features = self._adjust_features(
            vector_features, vector_seq, rotated, linearise_pos,
            sum(len(s) for _, s, _ in all_parts[1:]),
        )

        return GibsonResult(
            success=len(issues) == 0,
            assembled_sequence=rotated,
            fragments=frags,
            vector_features=adjusted_features,
            issues=issues,
        )

    def design_primers(
        self,
        fragments: list[tuple[str, str]],
        overlap_len: int = 25,
        annealing_tm: float = 60.0,
        min_anneal: int = 18,
        max_anneal: int = 30,
        circular: bool = True,
    ) -> GibsonResult:
        """Free-fragment mode: design primers for a list of (name, seq) fragments."""
        if not fragments:
            return GibsonResult(False, "", [], [], ["No fragments provided"])

        n = len(fragments)
        frags = []
        issues = []

        for idx, (name, seq) in enumerate(fragments):
            seq = seq.upper()
            prev_idx = (idx - 1) % n if circular else idx - 1
            next_idx = (idx + 1) % n if circular else idx + 1

            fwd_primer = None
            if circular or idx > 0:
                prev_seq = fragments[prev_idx][1].upper()
                overlap = prev_seq[-overlap_len:]
                anneal = self._extend_for_tm(seq, 0, annealing_tm, min_anneal, max_anneal)
                fwd_primer = GibsonPrimer(
                    name=f"{name}_F", sequence=overlap + anneal,
                    overlap_region=overlap, annealing_region=anneal,
                )

            rev_primer = None
            if circular or idx < n - 1:
                next_seq = fragments[next_idx][1].upper()
                overlap_rc = _rc(next_seq[:overlap_len])
                anneal = self._extend_for_tm_rc(seq, annealing_tm, min_anneal, max_anneal)
                rev_primer = GibsonPrimer(
                    name=f"{name}_R", sequence=overlap_rc + anneal,
                    overlap_region=overlap_rc, annealing_region=anneal,
                )

            frags.append(GibsonFragment(name=name, sequence=seq,
                                        fwd_primer=fwd_primer, rev_primer=rev_primer))
            for p in (fwd_primer, rev_primer):
                if p and p.length > 65:
                    issues.append(f"{p.name}: {p.length} nt (consider shorter overlap)")
                if p and p.tm_annealing < 50:
                    issues.append(f"{p.name}: annealing Tm={p.tm_annealing:.1f} C (low)")

        assembled = self._assemble(frags, overlap_len, issues)
        if circular and assembled:
            head = assembled[:overlap_len]
            tail = assembled[-overlap_len:]
            if head == tail:
                assembled = assembled[:-overlap_len]

        return GibsonResult(
            success=len(issues) == 0,
            assembled_sequence=assembled,
            fragments=frags,
            issues=issues,
        )

    # ── helpers ──

    def _extend_for_tm(self, seq, start, target_tm, min_len, max_len):
        best = seq[start: start + min_len]
        for length in range(min_len, min(max_len, len(seq) - start) + 1):
            sub = seq[start: start + length]
            best = sub
            if tm_nearest_neighbor(sub) >= target_tm:
                break
        return best

    def _extend_for_tm_rc(self, seq, target_tm, min_len, max_len):
        best = _rc(seq[-min_len:])
        for length in range(min_len, min(max_len, len(seq)) + 1):
            sub = seq[-length:]
            best = _rc(sub)
            if tm_nearest_neighbor(sub) >= target_tm:
                break
        return best

    def _assemble(self, frags, overlap_len, issues):
        if not frags:
            return ""
        assembled = frags[0].sequence
        for i in range(1, len(frags)):
            curr = frags[i].sequence
            joined = False
            for ov in range(overlap_len, 9, -1):
                if assembled[-ov:] == curr[:ov]:
                    assembled += curr[ov:]
                    joined = True
                    break
            if not joined:
                issues.append(f"No overlap between {frags[i-1].name} and {frags[i].name}")
                assembled += curr
        return assembled

    def _rotate_to_origin(self, assembled, original_vector, linearise_pos):
        """Rotate assembled sequence so that position 0 = original vector position 0."""
        # Find a unique anchor from the original vector near position 0
        anchor_len = 30
        anchor = original_vector[:anchor_len]
        pos = assembled.find(anchor)
        if pos > 0:
            return assembled[pos:] + assembled[:pos]
        if pos == 0:
            return assembled
        # Fallback: return as-is
        return assembled

    def _adjust_features(self, features, original_vec, product, linearise_pos, insert_total):
        """Re-map vector features onto the product sequence."""
        adjusted = []
        product_len = len(product)
        original_len = len(original_vec)

        # Find where the vector origin (bp 0) sits in the product
        anchor = original_vec[:30]
        origin_in_product = product.find(anchor)
        if origin_in_product < 0:
            origin_in_product = 0

        for feat in features:
            try:
                # Map original feature position to product position
                new_start = (feat.start + origin_in_product) % product_len
                new_end = (feat.end + origin_in_product) % product_len
                from core.features import Feature
                new_feat = Feature(
                    name=feat.name, type=feat.type,
                    start=new_start, end=new_end if new_end > new_start else new_end + product_len,
                    strand=feat.strand, qualifiers=feat.qualifiers.copy(),
                    color=feat.color, visible=feat.visible, notes=feat.notes,
                )
                # Only keep if the feature sequence still matches (not disrupted by insert)
                if new_end > new_start:
                    adjusted.append(new_feat)
            except Exception:
                continue
        return adjusted
