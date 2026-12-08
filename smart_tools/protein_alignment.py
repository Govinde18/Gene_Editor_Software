"""Bounded affine-gap protein alignment with explicit BLOSUM62 scoring."""
from Bio.Align import PairwiseAligner,substitution_matrices
from core.protein import normalize_protein,STANDARD


def align_proteins(reference,query,mode="global"):
    if mode not in ("global","local"):raise ValueError("Choose global or local alignment.")
    sequences=[]
    for text in (reference,query):
        peptide=normalize_protein(text)
        peptide=peptide[:-1] if peptide.endswith("*") else peptide
        if not peptide or set(peptide)-set(STANDARD+"BZX"):
            raise ValueError("BLOSUM62 supports standard residues plus B/Z/X; internal stops and J/U/O are unsupported.")
        sequences.append(peptide)
    reference,query=sequences
    if max(map(len,sequences))>20_000 or len(reference)*len(query)>25_000_000:
        raise ValueError("Protein alignment is limited to 20,000 residues per input and 25 million reference/query cells.")
    matrix=substitution_matrices.load("BLOSUM62")
    aligner=PairwiseAligner();aligner.mode=mode;aligner.substitution_matrix=matrix
    aligner.open_gap_score=-10;aligner.extend_gap_score=-0.5
    alignments=aligner.align(reference,query)
    try:alignment=alignments[0]
    except IndexError:raise ValueError("No positive-scoring local alignment was found.")
    coordinates=alignment.coordinates
    top=[];bottom=[]
    for index in range(coordinates.shape[1]-1):
        a,b=int(coordinates[0,index]),int(coordinates[0,index+1])
        c,d=int(coordinates[1,index]),int(coordinates[1,index+1])
        top.append(reference[a:b] if b>a else "-"*(d-c))
        bottom.append(query[c:d] if d>c else "-"*(b-a))
    top="".join(top);bottom="".join(bottom)
    matches=mismatches=unresolved=gaps=positive=0;markers=[]
    for a,b in zip(top,bottom):
        if "-" in (a,b):gaps+=1;markers.append(" ")
        elif a not in STANDARD or b not in STANDARD:unresolved+=1;markers.append("?")
        else:
            if matrix[a,b]>0:positive+=1
            if a==b:matches+=1;markers.append("|")
            else:mismatches+=1;markers.append(":" if matrix[a,b]>0 else ".")
    start=int(coordinates[0,0]);end=int(coordinates[0,-1])
    query_start=int(coordinates[1,0]);query_end=int(coordinates[1,-1])
    lines=[];r=start;q=query_start
    for index in range(0,len(top),60):
        a=top[index:index+60];b=bottom[index:index+60]
        next_r=r+len(a.replace("-",""));next_q=q+len(b.replace("-",""))
        lines.extend((f"Ref {r+1:>7}  {a}  {next_r}","             "+"".join(markers[index:index+60]),
                      f"Qry {q+1:>7}  {b}  {next_q}",""))
        r,q=next_r,next_q
    return {"score":float(alignment.score),"matches":matches,"mismatches":mismatches,
        "unresolved":unresolved,"gaps":gaps,"positive":positive,"columns":len(top),
        "identity":100*matches/len(top),"reference_start":start,"reference_end":end,
        "query_start":query_start,"query_end":query_end,"aligned_reference":top,"aligned_query":bottom,
        "text":"\n".join(lines),"mode":mode}
