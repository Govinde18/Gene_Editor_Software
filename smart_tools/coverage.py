"""Bounded, linear read-to-reference review; no consensus or variant calling.

Full queries are aligned with affine gaps and free reference flanks. Each read
is examined in both orientations. Nonunique best placements are excluded from
coverage, as are ambiguous bases and deletions. Coordinates are 1-based in reports.
"""
from core.sequence import normalize_dna, COMPLEMENT


def review_reads(reference, names, sequences, min_identity=80,circular=False,read_qualities=None,min_quality=0):
    from Bio.Align import PairwiseAligner
    reference = normalize_dna(reference)
    if not 0 <= min_identity <= 100: raise ValueError("Minimum identity must be 0–100%")
    sequences = [normalize_dna(s) for s in sequences]
    if not reference or not sequences or not all(sequences):
        raise ValueError("A reference and nonempty reads are required")
    if len(names) != len(sequences) or len(sequences) > 30:
        raise ValueError("Choose 1–30 named reads")
    if len(reference) > 200_000 or max(map(len, sequences)) > 20_000 or sum(map(len, sequences)) > 100_000:
        raise ValueError("Use a reference up to 200,000 bases, reads up to 20,000 bases and 100,000 total read bases.")
    if any(len(s) > len(reference) for s in sequences):
        raise ValueError("Reads must be no longer than the linear reference")
    if type(circular) is not bool or not 0<=min_quality<=60:raise ValueError('Invalid reference topology or quality filter')
    qualities=read_qualities or [None]*len(sequences)
    if len(qualities)!=len(sequences) or any(q is not None and (len(q)!=len(s) or any(v is not None and (type(v) is not int or not 0<=v<=100) for v in q)) for q,s in zip(qualities,sequences)):raise ValueError('Read qualities do not match the supplied calls')
    target=reference+reference if circular else reference;n=len(reference)
    if sum(len(target) * len(s) for s in sequences) > 12_500_000:
        raise ValueError("Coverage review is limited to 25 million cells across both strands. Use fewer or shorter reads.")
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                             open_gap_score=-5, extend_gap_score=-0.5)
    # Query-row terminal gaps correspond to unsequenced reference flanks.
    if hasattr(type(aligner), "left_deletion_score"):
        aligner.left_deletion_score = 0
        aligner.right_deletion_score = 0
    else:  # Biopython 1.84–1.85 naming.
        aligner.query_left_gap_score = 0
        aligner.query_right_gap_score = 0
    depth, differences, reads = [0] * len(reference), [], []
    for name, query,quality in zip(names, sequences,qualities):
        candidates = []
        for strand, oriented in ((1, query), (-1, query.translate(COMPLEMENT)[::-1])):
            alignments = aligner.align(target, oriented)
            # Only two optimal paths are needed to detect a nonunique placement;
            # never enumerate (or count) all optimal paths in repetitive DNA.
            for index, alignment in enumerate(alignments):
                candidates.append((alignment, strand, oriented))
                if index == (3 if circular else 1):
                    break
        if circular:
            unique={}
            for a,s,q in candidates:
                coords=a.coordinates;key=[];positions=[]
                for i in range(coords.shape[1]-1):
                    r0,r1=map(int,coords[0,i:i+2]);q0,q1=map(int,coords[1,i:i+2])
                    if r1>r0 and q0==q1 and q0 in (0,len(q)):continue
                    key.append((r0%n,r1-r0,q0,q1));positions.extend((r0,r1))
                if positions and max(positions)-min(positions)<=n:unique[(s,tuple(key))]=(a,s,q)
            candidates=list(unique.values())
            if not candidates:
                reads.append(dict(name=name,strand=1,start=0,end=0,identity=0,score=0,status='no supported placement — excluded',differences=0,segments=[],insertions=[]));continue
        score = max(a.score for a, _, _ in candidates)
        best = [(a, strand, s) for a, strand, s in candidates if abs(a.score - score) < 1e-8]
        alignment, strand, oriented = best[0]
        ambiguous = len(best) > 1
        bases, events, matches, aligned, gap_bases = [], [], 0, 0, 0
        segments, insertions = [], []
        oriented_quality=quality if strand==1 or quality is None else quality[::-1]
        def segment(start,text):
            while text:
                a=start%n if circular else start;count=min(len(text),n-a)
                segments.append(dict(start=a,sequence=text[:count]));text=text[count:];start+=count
        coords = alignment.coordinates
        ref_positions = []
        for column in range(coords.shape[1] - 1):
            r0, r1 = map(int, coords[0, column:column+2])
            q0, q1 = map(int, coords[1, column:column+2])
            if r1 > r0 and q1 > q0:
                segment(r0,oriented[q0:q1])
                for r, q in zip(range(r0, r1), range(q0, q1)):
                    ref_positions.append(r)
                    base = oriented[q]
                    aligned += 1
                    pos=r%n if circular else r
                    low=min_quality>0 and oriented_quality is not None and (oriented_quality[q] is None or oriented_quality[q]<min_quality)
                    if base in "ACGT" and reference[pos] in "ACGT":
                        if not low:bases.append(pos)
                        if base == reference[pos]: matches += 1
                        if low:events.append((pos+1,'low_quality',reference[pos],base))
                        elif base!=reference[pos]:events.append((pos+1, "substitution", reference[pos], base))
                    else:
                        events.append((pos+1, "unresolved", reference[pos], base))
            elif q1 > q0:
                insertions.append({"after": r0%n if circular else r0, "sequence": oriented[q0:q1]})
                gap_bases += q1-q0
                events.append((r0%n if circular else r0, "insertion after", "-", oriented[q0:q1]))
            elif q0 not in (0, len(oriented)):
                segment(r0,"-" * (r1-r0))
                gap_bases += r1-r0
                ref_positions.extend(range(r0, r1))
                events.append(((r0%n if circular else r0)+1, "deletion", target[r0:r1], "-"))
        status = "nonunique — excluded" if ambiguous else "placed"
        identity = round(100*matches/max(1, aligned+gap_bases), 2)
        if score <= 0 or not bases or identity < min_identity:
            status = "no supported placement — excluded"
        included = status == "placed"
        if included:
            for pos in bases: depth[pos] += 1
            for pos, kind, ref, alt in events:
                differences.append({"read": name, "position": pos, "kind": kind,
                                    "reference": ref, "observed": alt})
        reads.append({"name": name, "strand": strand, "start": ((min(ref_positions)%n if circular else min(ref_positions))+1) if ref_positions else 0,
                      "end": ((max(ref_positions)%n if circular else max(ref_positions))+1) if ref_positions else 0,
                      "identity": identity,
                      "score": score, "status": status, "differences": len(events),
                      "segments": segments if included else [],
                      "insertions": insertions if included else [],'wraps_origin':bool(circular and ref_positions and min(ref_positions)//n!=max(ref_positions)//n),'quality_known':quality is not None})
    uncovered, start = [], None
    for pos, value in enumerate(depth + [1]):
        if value == 0 and start is None: start = pos
        elif value and start is not None:
            uncovered.append([start+1, pos]); start = None
    return {"length": len(reference), "depth": depth, "reads": reads, "min_identity": min_identity,
            "differences": differences, "uncovered": uncovered,
            "covered": sum(d > 0 for d in depth), "max_depth": max(depth),
            "mean_depth": sum(depth)/len(depth),'circular':circular,'min_quality':min_quality}
