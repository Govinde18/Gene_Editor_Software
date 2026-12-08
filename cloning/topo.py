"""TOPO prepared-end sequence planning; end chemistry is an explicit assertion."""
from core.sequence import Sequence
from core.features import Feature
from cloning.gibson import _rc


def plan_topo(vector, insert, mode="Blunt", *, activated=False, insert_end="Blunt",
              phosphorylated=False, labelled=False, orientation="Forward", insert_name="Insert",donor=None):
    if any(s.file_metadata.get('strandedness')=='single' for s in (vector,donor) if s is not None):
        raise ValueError('TOPO requires double-stranded vector and insert cores; prepare the complementary strand separately.')
    if mode not in ("Blunt", "TA", "Directional"):
        raise ValueError("Choose blunt, TA or directional TOPO")
    if vector.is_circular or not activated:
        raise ValueError("Use a linear, TOPO-activated vector core and confirm its preparation")
    if not vector.seq or not insert or len(vector)+len(insert)>200_000 or set(vector.seq+insert)-set("ACGT"):
        raise ValueError("Use unambiguous A/C/G/T DNA, up to 200,000 total bases")
    if phosphorylated or labelled:
        raise ValueError("TOPO requires unphosphorylated, unblocked insert 5′ ends")
    if orientation not in ("Forward", "Reverse"):
        raise ValueError("Choose an insert orientation")
    if mode == "TA" and insert_end != "3′ A":
        raise ValueError("TOPO TA requires an insert with single 3′ A overhangs")
    if mode != "TA" and insert_end != "Blunt":
        raise ValueError("Blunt/directional TOPO requires a blunt PCR product")
    if mode == "Directional":
        if not insert.startswith("CACC") or insert.endswith("GGTG") or orientation != "Forward":
            raise ValueError("Directional TOPO requires forward CACC at one insert end only; reverse products are not modeled")
    oriented = insert if orientation == "Forward" else _rc(insert)
    # Inputs exclude single-stranded tails. TA adds vector top-strand 3'T
    # followed by insert core and insert top-strand 3'A, one copy of each.
    left, right = ("T", "A") if mode == "TA" else ("", "")
    seq = vector.seq + left + oriented + right
    product = Sequence(name=f"{vector.name}_TOPO",seq=seq,topology="circular",
                       description=f"TOPO {mode} prepared-end sequence plan")
    product.features = [f.copy() for f in vector.features]
    a = len(vector)+len(left)
    product.features.append(Feature(name=insert_name,start=a,end=a+len(oriented),strand=1 if orientation=="Forward" else -1))
    transferred=0
    if donor is not None:
        if donor.seq!=insert:raise ValueError('Annotated donor sequence does not match the prepared insert core')
        if orientation=='Reverse':
            from core.sequence_orientation import orient_sequence
            donor=orient_sequence(donor,'reverse_complement')
        for f in donor.features:
            parts=[[x+a,y+a] for x,y in f.parts] if f.parts else []
            product.features.append(f.copy(start=f.start+a,end=f.end+a,parts=parts));transferred+=1
    report = (f"TOPO {mode} — prepared-end sequence model\n"
              f"Vector double-stranded core: {len(vector)} bp; insert double-stranded core: {len(insert)} bp.\n"
              f"Orientation: {orientation}; product: {len(product)} bp circular.\n"
              "Inputs exclude single-stranded A/T or vector GTGG tails; directional insert includes its CACC bases.\n"
              "Vector activation and compatible ends are user-confirmed, not inferred from sequence.\n"
              f"Vector annotations and {transferred} complete annotated donor features are retained.\n"
              "TA adds one T and one A at the modeled junctions. Blunt/TA can produce both orientations.\n"
              "Review the exact supplied vector map; this model does not simulate topoisomerase chemistry, host repair or yield.")
    product.comments = report
    from core.assembly_junctions import attach_junctions
    attach_junctions(product,[(vector.name,insert_name,a,'Prepared vector/insert junction; '+mode),(insert_name,vector.name,a+len(oriented),'Prepared insert/vector junction; '+mode)])
    return product, report, [("Vector",insert_name,left or "Prepared end"),(insert_name,"Vector",right or "Prepared end")]
