"""Core unit tests (no GUI).  Run:  python tests/test_core.py"""
import sys, os, random, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.commands import InsertCommand, DeleteCommand, ReplaceCommand
from core.file_io.snapgene_writer import write_snapgene
from core.file_io.snapgene_parser import parse_snapgene
from restriction.digest import RestrictionDigestEngine, find_sites

ok=0; errs=[]
def T(name, fn):
    global ok
    try: fn(); print(f"  OK  {name}"); ok+=1
    except Exception as e:
        import traceback; traceback.print_exc(); print(f"  ERR {name}: {e}"); errs.append(name)

random.seed(1)
base = "".join(random.choice("ACGT") for _ in range(3000))
import re as _re
for _pat in ["GAATTC","GGATCC","GGTCTC","GAGACC"]:
    while _pat in base:
        i=base.find(_pat); base=base[:i]+"A"+base[i+1:]
    # also avoid sites created across our planted edits: fine for test
# plant sites
seq = base[:500] + "GAATTC" + base[506:1500] + "GGATCC" + base[1506:2500] + "GGTCTCA" + base[2507:]
def make():
    s = Sequence(name="pTest", seq=seq, topology="circular")
    s.features = [Feature("lacZ","CDS",100,700,1), Feature("ori","rep_origin",1000,1600,-1), Feature("AmpR","CDS",2000,2800,1)]
    s.primers = [Primer("F1", seq[100:122]), Primer("R1", Primer("x", seq[650:672]).sequence)]
    for p in s.primers: p.locate(s.seq, True)
    return s

def t_shift():
    s = make()
    s.insert_bases(50, "AAAA")
    assert s.features[0].start == 104 and s.features[0].end == 704
    assert s.primers[0].start == 104
    s.insert_bases(200, "GG")  # inside lacZ
    assert s.features[0].start == 104 and s.features[0].end == 706
    s.delete_bases(0, 10)
    assert s.features[0].start == 94
    r = s.delete_bases(94, 96)  # chop head of lacZ
    assert s.features[0].start == 94 and s.features[0].length == 600
    assert s.primers[0].start == 94
T("feature/primer shift", t_shift)

def t_undo():
    core = CoreEngine(); s = make(); core.set_sequence(s)
    L = len(s)
    core.do(InsertCommand(10, "ATGC")); assert core.seq_len == L+4
    core.do(DeleteCommand(0, 2)); assert core.seq_len == L+2
    core.do(ReplaceCommand(5, 10, "TT")); assert core.seq_len == L-1
    core.undo(); assert core.seq_len == L+2
    core.undo(); core.undo(); assert core.seq_len == L and core.seq_str == seq
    core.redo(); assert core.seq_len == L+4
    assert len(core.history) == 4
    core.undo_to(core.history[1]); assert core.seq_len == L
T("undo/redo/history", t_undo)

def t_roundtrip():
    s = make()
    p = os.path.join(tempfile.gettempdir(), "gge_test.dna")
    write_snapgene(s, p)
    r = parse_snapgene(p)
    assert r.seq == s.seq and r.topology == "circular" and r.name == "pTest"
    assert [(f.name,f.start,f.end,f.strand,f.color) for f in r.features] == [(f.name,f.start,f.end,f.strand,f.color) for f in s.features]
    assert [(x.name,x.sequence,x.start,x.end,x.strand) for x in r.primers] == [(x.name,x.sequence,x.start,x.end,x.strand) for x in s.primers]
    core = CoreEngine(); core.load_file(p); assert core.seq_len == len(seq)
    core.do(InsertCommand(0,"A")); core.save(); r2 = parse_snapgene(p); assert len(r2.seq)==len(seq)+1
T(".dna round trip", t_roundtrip)

def t_digest():
    core = CoreEngine(); core.set_sequence(make())
    eng = RestrictionDigestEngine(core)
    res = eng.digest(["EcoRI","BamHI"])
    assert len(res.cut_sites) == 2, res.cut_sites
    assert res.cut_sites[0].cut_top == 501 and res.cut_sites[0].overhang == "5'"
    assert sum(res.fragment_sizes) == len(seq)
    assert res.fragments[0].left_overhang == "AATT"
    # BsaI (non-palindromic) forward at 2500: GGTCTC N^ -> cut top 2507, bottom 2511
    b = find_sites(seq, "BsaI", True)
    assert any(x.cut_top == 2507 and x.cut_bottom == 2511 for x in b), b
    # bottom-strand BsaI
    rc = "GAGACC"
    s2 = base[:100] + "AAAAA" + rc + base[111:]
    b2 = find_sites(s2, "BsaI", False)
    assert any(x.strand == -1 and x.cut_top == 100 and x.cut_bottom == 104 for x in b2), b2
    u = eng.find_unique_cutters(6); assert "EcoRI" in u and "BamHI" in u
T("digest", t_digest)

print(f"{ok} ok, errors: {errs}")
sys.exit(1 if errs else 0)
