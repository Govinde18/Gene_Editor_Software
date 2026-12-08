"""Selected digest fragments with explicit two-junction compatibility."""
from dataclasses import dataclass
from restriction.digest import RestrictionDigestEngine, Fragment
from cloning.gibson import _rc
from core.sequence import Sequence
from core.features import Feature


def compatible(a, ak, b, bk):
    return ak == bk and (ak == "blunt" or (bool(a) and a == b))


def reverse_fragment(f):
    # A top-strand digest slice owns the left 5' overhang or the right 3'
    # overhang. Exchanging strands must exchange those staggered termini too.
    s = f.sequence
    left = f.left_overhang if f.left_type == "5'" else ""
    right = f.right_overhang if f.right_type == "3'" else ""
    if left:
        s = s[len(left):]
    if right:
        s = s[:-len(right)]
    s = _rc(s)
    if f.right_type == "5'":
        s = _rc(f.right_overhang) + s
    if f.left_type == "3'":
        s += _rc(f.left_overhang)
    return Fragment(f.start, f.end, s, f.right_enzyme, f.left_enzyme,
                    _rc(f.right_overhang), _rc(f.left_overhang), f.right_type, f.left_type)


def digest_choices(seq, circular, enzymes, chemistry=None):
    if not seq or set(seq.upper()) - set("ACGT"):
        raise ValueError("Restriction cloning requires unambiguous A/C/G/T DNA")
    if len(seq) > 200_000:
        raise ValueError("Restriction cloning is limited to 200,000 bases per source")
    result = RestrictionDigestEngine(None).digest(enzymes, seq=seq, circular=circular,chemistry=chemistry)
    for name in enzymes:
        if not any(s.enzyme == name for s in result.cut_sites):
            raise ValueError(f"{name} does not cut this source")
    # Natural ends have no specified phosphorylation/overhang chemistry.
    return [f for f in result.fragments if f.left_enzyme and f.right_enzyme and f.size>
        (len(f.left_overhang) if f.left_type=="5'" else 0)+(len(f.right_overhang) if f.right_type=="3'" else 0)]


def compatible_pairs(backbones, inserts):
    pairs = []
    if len(backbones) * len(inserts) > 20_000:
        raise ValueError("Too many fragment combinations; choose fewer enzymes or shorter sources")
    for a, v in enumerate(backbones):
        for b, original in enumerate(inserts):
            for orientation, i in (("Forward", original), ("Reverse", reverse_fragment(original))):
                if compatible(v.right_overhang, v.right_type, i.left_overhang, i.left_type) and compatible(i.right_overhang, i.right_type, v.left_overhang, v.left_type):
                    pairs.append((a, b, orientation))
    return pairs


def selected_product(vector, backbone, insert, orientation="Forward", insert_name="Insert"):
    i = insert if orientation == "Forward" else reverse_fragment(insert)
    if orientation not in ("Forward", "Reverse"):
        raise ValueError("Choose forward or reverse orientation")
    if not all((backbone.left_enzyme, backbone.right_enzyme, i.left_enzyme, i.right_enzyme)):
        raise ValueError("Select fragments bounded by restriction cuts on both ends")
    if not (compatible(backbone.right_overhang, backbone.right_type, i.left_overhang, i.left_type) and
            compatible(i.right_overhang, i.right_type, backbone.left_overhang, backbone.left_type)):
        raise ValueError("Selected fragments have incompatible junctions")
    product = Sequence(name=f"{vector.name}_{insert_name}", seq=backbone.sequence + i.sequence,
                       topology="circular", description="Ligation of explicitly selected digest fragments")
    # Preserve only fully retained vector feature parts, in fragment coordinates.
    n = len(vector)
    for f in vector.features:
        mapped = []
        for a, b in f.parts or [(f.start, f.end)]:
            off = (a - backbone.start) % n
            if not 0 <= a < b <= n or off + b-a > backbone.size:
                break
            mapped.append([off, off+b-a])
        else:
            product.features.append(f.copy(start=min(a for a,b in mapped), end=max(b for a,b in mapped), parts=mapped if f.parts else []))
    product.features.append(Feature(name=insert_name, start=backbone.size, end=len(product),
                                    strand=1 if orientation == "Forward" else -1, color="#E87722"))
    report = (f"Restriction cloning — selected-fragment sequence product\n"
              f"Backbone: {backbone.size} bp, cut boundaries {backbone.start} → {backbone.end}\n"
              f"Insert: {len(i.sequence)} bp, cut boundaries {insert.start} → {insert.end}, {orientation}\n"
              f"Product: {len(product)} bp circular\n"
              "Both junctions have compatible modeled ends. Fresh restriction cuts carry 5′ phosphates; subsequent dephosphorylation must be declared. Reaction yield is not simulated.\n"
              "Fully retained vector annotations are copied; donor annotations and disrupted vector annotations require review.")
    product.comments = report
    from core.assembly_junctions import attach_junctions
    attach_junctions(product,[(vector.name,insert_name,backbone.size,'Compatible declared digest ends'),(insert_name,vector.name,len(product),'Circular closure of compatible digest ends')])
    return product, report
