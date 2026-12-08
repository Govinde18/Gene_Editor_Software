"""TA/GC single 3′ tail ligation with explicit preparation declarations."""
from core.sequence import Sequence,normalize_dna
from core.features import Feature
from core.chemistry import ligation_status,default_chemistry


def plan_tail_cloning(vector,insert,position=0,method="TA",prepared_vector=False,
                      vector_phosphate="unknown",insert_phosphate="unknown",insert_name="Insert"):
    if vector.file_metadata.get('strandedness')=='single':raise ValueError('TA/GC cloning requires a double-stranded vector core.')
    insert=normalize_dna(insert)
    if method not in ("TA","GC") or not insert or set(vector.seq+insert)-set("ACGT"):
        raise ValueError("Choose TA or GC and unambiguous vector/insert DNA")
    if len(vector)+len(insert)>200_000:raise ValueError("Tail cloning is limited to 200,000 total core bases")
    if prepared_vector:
        if vector.is_circular:raise ValueError("A prepared tailed vector must be a linear double-stranded core")
        position=len(vector)
    elif not vector.is_circular:raise ValueError("Use a circular vector opening, or select a prepared linear core")
    if not 0<=position<=len(vector):raise ValueError("Choose a valid vector opening")
    chemistry=ligation_status(vector_phosphate,insert_phosphate)
    vt,it=("T","A") if method=="TA" else ("C","G")
    left,right=vector.seq[:position],vector.seq[position:]
    seq=left+vt+insert+it+right
    product=vector.clone();product.seq=seq;product.topology="circular"
    product.name=f"{vector.name}_{method}";product.chemistry=default_chemistry()
    shift=len(insert)+2;features=[]
    for f in vector.features:
        mapped=[]
        for a,b in f.parts or [(f.start,f.end)]:
            if b<=position:mapped.append([a,b])
            elif a>=position:mapped.append([a+shift,b+shift])
            else:break
        else:
            new=f.copy(start=min(a for a,b in mapped),end=max(b for a,b in mapped),parts=mapped if f.parts else [])
            if "transl_except" in new.qualifiers or "ribosomal_slippage" in new.qualifiers:new.qualifiers["gge_translation_review"]="Review coordinates after cloning"
            features.append(new)
    features.append(Feature(name=insert_name,start=position+1,end=position+1+len(insert)))
    product.features=features;product.primers=[];product.dna_colors=[];product.history_colors=[]
    report=(f"{method} cloning — {len(product)} bp circular sequence plan\n"
            f"Vector core opened at boundary {position}; single vector 3′ {vt} and insert 3′ {it} tails are assumed prepared.\n"
            f"Top-strand junctions retain one {vt} before the oriented insert and one {it} after it.\n{chemistry}\n"
            "Core inputs exclude the single-stranded tails. Tailing efficiency, ligase kinetics and host repair are not simulated.\n"
            "Non-directional ligation: both insert orientations are possible. Mixed methylation is unknown; donor annotations and original primer/colour tracks require separate review.")
    product.comments=report
    from core.assembly_junctions import attach_junctions
    attach_junctions(product,[(vector.name,insert_name,position+1,f'Modeled vector {vt} tail precedes insert core'),(insert_name,vector.name,position+1+len(insert),f'Modeled insert {it} tail follows insert core')])
    return product,report
