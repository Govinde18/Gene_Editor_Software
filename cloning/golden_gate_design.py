"""PCR preparation and measured-count assessment for Golden Gate fragments."""
import json
import math
from pathlib import Path
from cloning.gibson import GibsonAssembly, GibsonPrimer, _rc
from cloning.golden_gate import TYPE_IIS_ENZYMES, GoldenGateAssembly
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES


def prepare_golden_gate(parts, enzyme="BsaI", *, terminal_overhangs=False,
                        target_tm=60, min_anneal=18, max_anneal=30, clamp="GCGC"):
    """Parts: (name, double-stranded template, left overhang, right overhang).

    Default appends fusion bases; terminal mode reuses template terminal bases.
    Products are digested again by the regular simulator before acceptance.
    """
    if enzyme not in GOLDEN_GATE_ENZYMES:
        raise ValueError("Choose a supported Type IIS enzyme")
    if not 1 <= len(parts) <= 30 or sum(len(s) for _,s,_,_ in parts)>200_000:
        raise ValueError("Use 1–30 fragments and no more than 200,000 template bases")
    if not math.isfinite(target_tm) or not 45<=target_tm<=75 or not 15<=min_anneal<=max_anneal<=45:
        raise ValueError("Check primer annealing lengths and target Tm")
    if not 2<=len(clamp)<=9 or set(clamp)-set("ACGT"):
        raise ValueError("Supply 2–9 unambiguous bases upstream of the enzyme site")
    info = GOLDEN_GATE_ENZYMES[enzyme]
    site, offset, width = info["pattern"], info["cut_offset"], info["overhang"]
    prefix = clamp+site+"A"*offset
    suffix = "T"*offset+_rc(site)+_rc(clamp)
    designer, primers, prepared, warnings = GibsonAssembly(), [], [], []
    for index, (name, raw, left, right) in enumerate(parts):
        seq, left, right = raw.upper(), left.upper(), right.upper()
        if len(seq)<max(40,2*width,min_anneal) or set(seq)-set("ACGT"):
            raise ValueError(f"{name}: use an unambiguous template of at least 40 bases")
        if len(left)!=width or len(right)!=width or set(left+right)-set("ACGT"):
            raise ValueError(f"{name}: supply {width}-base A/C/G/T overhangs")
        if site in seq or _rc(site) in seq:
            raise ValueError(f"{name}: internal {enzyme} site; choose another enzyme or edit the template")
        if terminal_overhangs and (not seq.startswith(left) or not seq.endswith(right)):
            raise ValueError(f"{name}: terminal overhangs must exactly match the template ends")
        extra_left, extra_right = ("", "") if terminal_overhangs else (left, right)
        f = designer._extend_for_tm(seq,0,target_tm,min_anneal,max_anneal)
        r = designer._extend_for_tm_rc(seq,target_tm,min_anneal,max_anneal)
        tail_f, tail_r = prefix+extra_left, _rc(extra_right+suffix)
        primers += [GibsonPrimer(f"{index+1}_{name}_F",tail_f+f,tail_f,f),
                    GibsonPrimer(f"{index+1}_{name}_R",tail_r+r,tail_r,r)]
        amplicon = prefix+extra_left+seq+extra_right+suffix
        frag, issues = GoldenGateAssembly(enzyme).process_fragment(name,amplicon)
        if issues or frag.overhang_5p!=left or frag.overhang_3p!=right:
            raise ValueError(f"{name}: the designed amplicon creates additional or invalid Type IIS sites")
        prepared.append((name,amplicon))
    for p in primers:
        if p.tm_annealing < target_tm:
            warnings.append(f"{p.name}: annealing Tm below target")
        if p.length > 65:
            warnings.append(f"{p.name}: long primer ({p.length} nt)")
    warnings.append("Terminal bases are reused." if terminal_overhangs else "Fusion overhang bases are added to the templates; each assembled junction retains one copy. This changes the intended construct sequence.")
    return prepared, primers, warnings


def load_ligation_data(path):
    path=Path(path)
    if path.stat().st_size>8_000_000:
        raise ValueError("Ligation dataset exceeds 8 MB")
    data=json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema")!="gge-ligation-counts-v1":
        raise ValueError("Expected gge-ligation-counts-v1 JSON")
    for key in ("source","conditions"):
        if not isinstance(data.get(key),str) or not data[key].strip() or len(data[key])>2000:
            raise ValueError("Measured ligation data must identify its source and experimental conditions")
    counts=data.get("counts")
    if not isinstance(counts,dict) or not 1<=len(counts)<=256:
        raise ValueError("Expected a measured-count matrix")
    for a,row in counts.items():
        if len(a) not in (3,4) or set(a)-set("ACGT") or not isinstance(row,dict) or len(row)>256:
            raise ValueError("Invalid matrix overhang/row")
        for b,value in row.items():
            if len(b)!=len(a) or set(b)-set("ACGT") or type(value) not in (int,float) or not math.isfinite(value) or value<0:
                raise ValueError("Matrix counts must be finite nonnegative numbers with equal-length overhangs")
    return data


def assess_ligation(overhangs, data):
    unique=list(dict.fromkeys(overhangs))
    if not unique:
        raise ValueError("No overhangs to assess")
    if any(s==_rc(s) for s in unique) or any(_rc(s) in unique for s in unique):
        raise ValueError("Self-complementary or reverse-complement duplicate junctions make the intended pairing ambiguous")
    participants=set(unique+[_rc(s) for s in unique])
    rows, total=[],1.0
    for s in unique:
        directional=[]
        for a in (s,_rc(s)):
            row=data["counts"].get(a,{})
            if any(b not in row for b in participants):
                raise ValueError(f"Measured matrix is incomplete for overhang {a}; missing values are not assumed zero")
            denominator=sum(row[b] for b in participants)
            if not math.isfinite(denominator) or denominator<=0:
                raise ValueError(f"No measured ligations for overhang {a}")
            directional.append(row[_rc(a)]/denominator)
        probability=min(directional)
        rows.append((s,probability));total*=probability
    return rows,total


def fidelity_report(overhangs,data):
    if data is None:
        return "Measured ligation fidelity: unavailable — load a measured-count dataset with source and conditions."
    try: rows,total=assess_ligation(overhangs,data)
    except ValueError as exc:return f"Measured ligation fidelity: unavailable — {exc}"
    return "\n".join([f"Measured-count source: {data['source']}",f"Conditions: {data['conditions']}",
        "Conditional correct-pair estimate: minimum of the two end-specific correct/total count ratios per junction; product across unique junctions.",
        *[f"{s}: {p:.2%}" for s,p in rows],f"Combined conditional estimate: {total:.2%}",
        "Equal end abundance and independent junctions assumed; this is not reaction yield or a guaranteed correct-clone fraction."])
