"""Golden Gate Assembly simulation (BsaI / BsmBI / BbsI / SapI)."""

from __future__ import annotations
import re
from dataclasses import dataclass, field
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


# Type IIS enzyme definitions (only what Golden Gate needs)
TYPE_IIS_ENZYMES = {
    "BsaI":  {"pattern": "GGTCTC", "cut_offset": 1, "overhang": 4},
    "BsmBI": {"pattern": "CGTCTC", "cut_offset": 1, "overhang": 4},
    "BbsI":  {"pattern": "GAAGAC", "cut_offset": 2, "overhang": 4},
    "SapI":  {"pattern": "GCTCTTC", "cut_offset": 1, "overhang": 3},
}


@dataclass
class GGCutSite:
    position: int       # cut position on top strand (0-based)
    strand: int         # +1 = recognition on top strand, -1 = bottom
    overhang: str       # 4-nt sticky end produced


@dataclass
class GGFragment:
    name: str
    sequence: str       # original input sequence
    insert: str         # excised insert between cuts
    overhang_5p: str    # sticky end at 5'
    overhang_3p: str    # sticky end at 3'
    cut_sites: list[GGCutSite] = field(default_factory=list)
    source_index: int = -1       # stable input-row identity after ligation ordering


@dataclass
class GoldenGateResult:
    success: bool
    assembled_sequence: str
    fragments: list[GGFragment]
    ligation_order: list[str]
    issues: list[str] = field(default_factory=list)

    def to_sequence(self,circular=True,name="Golden_Gate_product"):
        if not self.success:raise ValueError("Resolve Golden Gate issues before creating a product")
        from core.sequence import Sequence
        from core.features import Feature
        product=Sequence(name=name,seq=self.assembled_sequence,topology="circular" if circular else "linear",
                         description="Golden Gate sequence-end assembly of prepared Type IIS-flanked fragments")
        n=len(product);offset=0;junctions=[]
        for i,fragment in enumerate(self.fragments):
            overlap=len(fragment.overhang_5p)
            start=0 if i==0 else offset-overlap
            if i:junctions.append((self.fragments[i-1].name,fragment.name,start,f'Start of shared {overlap}-nt overhang: {fragment.overhang_5p}'))
            end=start+len(fragment.insert)
            if end-start>=n:parts=[];a,b=0,n
            elif end>n:parts=[[start,n],[0,end-n]];a,b=0,n
            else:parts=[];a,b=start,end
            product.features.append(Feature(name=fragment.name,start=a,end=b,parts=parts,color=["#4A90D9","#E87722","#2ECC71"][i%3]))
            offset=end
        product.comments=self.report()
        if circular and self.fragments:junctions.append((self.fragments[-1].name,self.fragments[0].name,0,'Circular closing overhang: '+self.fragments[0].overhang_5p))
        from core.assembly_junctions import attach_junctions
        attach_junctions(product,junctions)
        return product

    def report(self) -> str:
        lines = [f"Golden Gate Assembly — {'SUCCESS' if self.success else 'ISSUES'}"]
        lines.append(f"Enzyme: see fragment details")
        lines.append(f"Assembled length: {len(self.assembled_sequence):,} bp")
        lines.append(f"Ligation order: {' → '.join(self.ligation_order)}")
        lines.append("")
        for f in self.fragments:
            lines.append(f"  {f.name}: [{f.overhang_5p}]--{len(f.insert)} bp--[{f.overhang_3p}]")
        palindromic=sorted({ov for f in self.fragments for ov in (f.overhang_5p,f.overhang_3p) if ov and ov==_rc(ov)})
        if palindromic:lines.append("Review self-complementary overhangs (competing ligations possible): "+", ".join(palindromic))
        lines.append("Sequence-end compatibility model; ligation fidelity is not estimated.")
        if self.issues:
            lines.append("\nIssues:")
            for i in self.issues:
                lines.append(f"  - {i}")
        return "\n".join(lines)


class GoldenGateAssembly:
    def __init__(self, enzyme: str = "BsaI"):
        if enzyme not in GOLDEN_GATE_ENZYMES:
            raise ValueError(f"Unsupported Golden Gate enzyme: {enzyme}")
        self.enzyme = enzyme
        self.info = GOLDEN_GATE_ENZYMES[enzyme]
        self.pattern = self.info["pattern"]
        self.cut_offset = self.info["cut_offset"]
        self.ov_len = self.info["overhang"]

    def find_cut_sites(self, seq: str) -> list[GGCutSite]:
        """Find Type IIS recognition sites and compute cut positions + overhangs."""
        seq = seq.upper()
        sites = []
        pat_len = len(self.pattern)

        # Top strand matches → enzyme cuts downstream
        for m in re.finditer('(?='+self.pattern+')', seq):
            cut_pos = m.start()+pat_len + self.cut_offset
            if cut_pos + self.ov_len <= len(seq):
                overhang = seq[cut_pos: cut_pos + self.ov_len]
                sites.append(GGCutSite(position=cut_pos, strand=1, overhang=overhang))

        # Bottom strand matches (RC pattern on top strand) → enzyme cuts upstream
        rc_pattern = _rc(self.pattern)
        for m in re.finditer('(?='+rc_pattern+')', seq):
            cut_pos = m.start() - self.cut_offset
            if cut_pos - self.ov_len >= 0:
                overhang = seq[cut_pos - self.ov_len: cut_pos]
                sites.append(GGCutSite(position=cut_pos, strand=-1, overhang=overhang))

        return sorted(sites, key=lambda s: s.position)

    def process_fragment(self, name: str, seq: str) -> tuple[GGFragment, list[str]]:
        """Extract insert and overhangs from a single fragment."""
        seq = seq.upper()
        issues = []
        sites = self.find_cut_sites(seq)

        if len(sites) != 2:
            issues.append(f"'{name}': needs exactly 2 {self.enzyme} sites, found {len(sites)}")
            return GGFragment(name=name, sequence=seq, insert=seq,
                              overhang_5p="", overhang_3p="", cut_sites=sites), issues

        # Use first and last cut sites
        fwd_sites = [s for s in sites if s.strand == 1]
        rev_sites = [s for s in sites if s.strand == -1]

        if len(fwd_sites) != 1 or len(rev_sites) != 1:
            issues.append(f"'{name}': sites must face inward (one forward and one reverse)")
            return GGFragment(name, seq, "", "", "", sites), issues
        s1, s2 = fwd_sites[0], rev_sites[0]

        # Extract insert between the two cut positions
        start = s1.position
        end = s2.position
        if start >= end:
            issues.append(f"'{name}': cut site order invalid ({start} >= {end})")
            return GGFragment(name=name, sequence=seq, insert=seq,
                              overhang_5p="", overhang_3p="", cut_sites=sites), issues

        insert = seq[start:end]
        overhang_5p = seq[start: start + self.ov_len]
        overhang_3p = seq[end - self.ov_len: end]
        if set(overhang_5p+overhang_3p)-set("ACGT"):
            issues.append(f"'{name}': resolve ambiguous bases in the overhangs")

        return GGFragment(
            name=name, sequence=seq, insert=insert,
            overhang_5p=overhang_5p, overhang_3p=overhang_3p,
            cut_sites=sites,
        ), issues

    def simulate(self, fragments: list[tuple[str, str]], circular: bool = True) -> GoldenGateResult:
        """Simulate Golden Gate assembly from (name, sequence) pairs."""
        all_issues = []
        processed = []

        for source_index,(name, seq) in enumerate(fragments):
            frag, issues = self.process_fragment(name, seq)
            frag.source_index=source_index
            all_issues.extend(issues)
            if frag.overhang_5p and frag.overhang_3p:
                processed.append(frag)

        if not processed:
            return GoldenGateResult(False, "", [], [], all_issues + ["No valid fragments"])

        # ── Check overhang uniqueness ──
        all_overhangs = []
        for f in processed:
            all_overhangs.extend([f.overhang_5p, f.overhang_3p])
        # Each overhang should appear exactly twice (once as 3' of one, 5' of next)
        from collections import Counter
        ov_counts = Counter(all_overhangs)
        for ov, count in ov_counts.items():
            if count > 2:
                all_issues.append(f"Overhang '{ov}' appears {count} times — ambiguous ligation")

        # ── Order fragments by matching 3'→5' overhangs ──
        if not circular and len(processed)>1:
            right_ends={f.overhang_3p for f in processed}
            starts=[f for f in processed if f.overhang_5p not in right_ends]
            if len(starts)==1:
                processed=[starts[0]]+[f for f in processed if f is not starts[0]]
            else:
                all_issues.append("Linear assembly requires one unambiguous starting fragment")
        ordered = self._order_fragments(processed, all_issues)

        # ── Assemble ──
        assembled = ""
        for i, frag in enumerate(ordered):
            if i == 0:
                assembled = frag.insert
            else:
                # Trim the 5' overhang (it's the sticky end, already in previous frag's 3')
                assembled += frag.insert[self.ov_len:]

        # Circular: verify first 5' matches last 3'
        if circular and ordered:
            if ordered[0].overhang_5p == ordered[-1].overhang_3p:
                assembled = assembled[:-self.ov_len]  # one copy of the circular junction
            else:
                all_issues.append(
                    f"Cannot circularize: first 5'={ordered[0].overhang_5p} "
                    f"≠ last 3'={ordered[-1].overhang_3p}"
                )
        if not assembled:all_issues.append("Assembly would produce an empty sequence")

        return GoldenGateResult(
            success=len(all_issues) == 0,
            assembled_sequence=assembled,
            fragments=ordered,
            ligation_order=[f.name for f in ordered],
            issues=all_issues,
        )

    def _order_fragments(self, frags: list[GGFragment], issues: list) -> list[GGFragment]:
        """Order fragments so that overhang_3p[i] == overhang_5p[i+1]."""
        if len(frags) <= 1:
            return frags

        # Build lookup: overhang_5p → fragment
        lookup_5p = {f.overhang_5p: f for f in frags}

        ordered = [frags[0]]
        remaining = set(id(f) for f in frags[1:])

        for _ in range(len(frags) - 1):
            last_3p = ordered[-1].overhang_3p
            nxt = lookup_5p.get(last_3p)
            if nxt and id(nxt) in remaining:
                ordered.append(nxt)
                remaining.discard(id(nxt))
            else:
                issues.append(f"No fragment with 5' overhang '{last_3p}' after '{ordered[-1].name}'")
                # Add any remaining fragment to keep going
                for f in frags:
                    if id(f) in remaining:
                        ordered.append(f)
                        remaining.discard(id(f))
                        break

        return ordered
