"""Restriction enzyme database.

Each entry: name -> {
    pattern      recognition sequence (IUPAC, top strand 5'->3')
    cut_fwd      cut offset on the top strand, relative to pattern start
    cut_rev      cut offset on the bottom strand, in top-strand coordinates
    overhang     "5'" | "3'" | "blunt"
    overhang_len number of single-stranded bases left after cutting
    type         "IIP" (palindromic / cuts within site) or "IIS" (cuts outside)
    site_len     number of defined (non-N) bases in the recognition sequence
}

Data is declared with the conventional REBASE notation:
    "G^AATTC"       caret marks the top-strand cut inside the site
    "GGTCTC(1/5)"   Type IIS: cuts 1 nt after the site (top) / 5 nt (bottom)
"""

from __future__ import annotations
import re

# --------------------------------------------------------------------------- #
# Source table (REBASE / NEB conventions)
# --------------------------------------------------------------------------- #
_RAW = """
AatII GACGT^C
AccI GT^MKAC
Acc65I G^GTACC
AciI C^CGC
AclI AA^CGTT
AcuI CTGAAG(16/14)
AfeI AGC^GCT
AflII C^TTAAG
AflIII A^CRYGT
AgeI A^CCGGT
AhdI GACNNN^NNGTC
AleI CACNN^NNGTG
AluI AG^CT
AlwNI CAGNNN^CTG
ApaI GGGCC^C
ApaLI G^TGCAC
ApoI R^AATTY
AscI GG^CGCGCC
AseI AT^TAAT
AsiSI GCGAT^CGC
AvaI C^YCGRG
AvaII G^GWCC
AvrII C^CTAGG
BaeGI GKGCM^C
BamHI G^GATCC
BanI G^GYRCC
BanII GRGCY^C
BbsI GAAGAC(2/6)
BbvCI CC^TCAGC
BbvI GCAGC(8/12)
BccI CCATC(4/5)
BceAI ACGGC(12/14)
BciVI GTATCC(6/5)
BclI T^GATCA
BcoDI GTCTC(1/5)
BfaI C^TAG
BfuAI ACCTGC(4/8)
BglI GCCNNNN^NGGC
BglII A^GATCT
BlpI GC^TNAGC
BmgBI CAC^GTC
BmrI ACTGGG(5/4)
BmtI GCTAG^C
BpmI CTGGAG(16/14)
Bpu10I CC^TNAGC
BpuEI CTTGAG(16/14)
BsaAI YAC^GTR
BsaBI GATNN^NNATC
BsaHI GR^CGYC
BsaI GGTCTC(1/5)
BsaJI C^CNNGG
BsaWI W^CCGGW
BseRI GAGGAG(10/8)
BseYI C^CCAGC
BsgI GTGCAG(16/14)
BsiEI CGRY^CG
BsiHKAI GWGCW^C
BsiWI C^GTACG
BslI CCNNNNN^NNGG
BsmAI GTCTC(1/5)
BsmBI CGTCTC(1/5)
BsmFI GGGAC(10/14)
BsmI GAATGC(1/-1)
BsoBI C^YCGRG
Bsp1286I GDGCH^C
BspCNI CTCAG(9/7)
BspDI AT^CGAT
BspEI T^CCGGA
BspHI T^CATGA
BspMI ACCTGC(4/8)
BspQI GCTCTTC(1/4)
BsrBI CCG^CTC
BsrDI GCAATG(2/0)
BsrFI R^CCGGY
BsrGI T^GTACA
BsrI ACTGG(1/-1)
BssHII G^CGCGC
BssSI C^ACGAG
BstAPI GCANNNN^NTGC
BstBI TT^CGAA
BstEII G^GTNACC
BstNI CC^WGG
BstUI CG^CG
BstXI CCANNNNN^NTGG
BstYI R^GATCY
BstZ17I GTA^TAC
Bsu36I CC^TNAGG
BtgI C^CRYGG
BtgZI GCGATG(10/14)
BtsCI GGATG(2/0)
BtsI GCAGTG(2/0)
Cac8I GCN^NGC
ClaI AT^CGAT
CviAII C^ATG
CviKI-1 RG^CY
CviQI G^TAC
DdeI C^TNAG
DpnI GA^TC
DpnII ^GATC
DraI TTT^AAA
DraIII CACNNN^GTG
DrdI GACNNNN^NNGTC
EaeI Y^GGCCR
EagI C^GGCCG
EarI CTCTTC(1/4)
EciI GGCGGA(11/9)
Eco53kI GAG^CTC
EcoNI CCTNN^NNNAGG
EcoO109I RG^GNCCY
EcoRI G^AATTC
EcoRV GAT^ATC
FatI ^CATG
FauI CCCGC(4/6)
Fnu4HI GC^NGC
FokI GGATG(9/13)
FseI GGCCGG^CC
FspI TGC^GCA
HaeII RGCGC^Y
HaeIII GG^CC
HgaI GACGC(5/10)
HhaI GCG^C
HincII GTY^RAC
HindIII A^AGCTT
HinfI G^ANTC
HinP1I G^CGC
HpaI GTT^AAC
HpaII C^CGG
HphI GGTGA(8/7)
Hpy166II GTN^NAC
Hpy188I TCN^GA
Hpy188III TC^NNGA
Hpy99I CGWCG^
HpyAV CCTTC(6/5)
HpyCH4III ACN^GT
HpyCH4IV A^CGT
HpyCH4V TG^CA
KasI G^GCGCC
KpnI GGTAC^C
MboI ^GATC
MboII GAAGA(8/7)
MfeI C^AATTG
MluCI ^AATT
MluI A^CGCGT
MlyI GAGTC(5/5)
MmeI TCCRAC(20/18)
MnlI CCTC(7/6)
MscI TGG^CCA
MseI T^TAA
MslI CAYNN^NNRTG
MspA1I CMG^CKG
MspI C^CGG
MwoI GCNNNNN^NNGC
NaeI GCC^GGC
NarI GG^CGCC
NciI CC^SGG
NcoI C^CATGG
NdeI CA^TATG
NgoMIV G^CCGGC
NheI G^CTAGC
NlaIII CATG^
NlaIV GGN^NCC
NotI GC^GGCCGC
NruI TCG^CGA
NsiI ATGCA^T
NspI RCATG^Y
PacI TTAAT^TAA
PaeR7I C^TCGAG
PciI A^CATGT
PflFI GACN^NNGTC
PflMI CCANNNN^NTGG
PleI GAGTC(4/5)
PluTI GGCGC^C
PmeI GTTT^AAAC
PmlI CAC^GTG
PpuMI RG^GWCCY
PshAI GACNN^NNGTC
PsiI TTA^TAA
PspGI ^CCWGG
PspOMI G^GGCCC
PspXI VC^TCGAGB
PstI CTGCA^G
PvuI CGAT^CG
PvuII CAG^CTG
RsaI GT^AC
RsrII CG^GWCCG
SacI GAGCT^C
SacII CCGC^GG
SalI G^TCGAC
SapI GCTCTTC(1/4)
Sau3AI ^GATC
Sau96I G^GNCC
SbfI CCTGCA^GG
ScaI AGT^ACT
ScrFI CC^NGG
SexAI A^CCWGGT
SfaNI GCATC(5/9)
SfcI C^TRYAG
SfiI GGCCNNNN^NGGCC
SfoI GGC^GCC
SgrAI CR^CCGGYG
SmaI CCC^GGG
SmlI C^TYRAG
SnaBI TAC^GTA
SpeI A^CTAGT
SphI GCATG^C
SrfI GCCC^GGGC
SspI AAT^ATT
StuI AGG^CCT
StyD4I ^CCNGG
StyI C^CWWGG
SwaI ATTT^AAAT
TaqI T^CGA
TfiI G^AWTC
TseI G^CWGC
Tsp45I ^GTSAC
TspMI C^CCGGG
Tth111I GACN^NNGTC
XbaI T^CTAGA
XcmI CCANNNNN^NNNNTGG
XhoI C^TCGAG
XmaI C^CCGGG
XmnI GAANN^NNTTC
ZraI GAC^GTC
"""

IUPAC_MAP = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "N": "[ACGT]", "R": "[AG]", "Y": "[CT]", "S": "[GC]",
    "W": "[AT]",   "K": "[GT]", "M": "[AC]", "B": "[CGT]",
    "D": "[AGT]",  "H": "[ACT]", "V": "[ACG]",
}

_COMP = str.maketrans("ACGTNRYSWKMBDHV", "TGCANYRSWMKVHDB")


def pattern_to_regex(pattern: str) -> str:
    return "".join(IUPAC_MAP.get(ch, ch) for ch in pattern.upper())


def reverse_complement_pattern(pattern: str) -> str:
    return pattern.upper().translate(_COMP)[::-1]


def _parse_entry(name: str, spec: str) -> dict:
    m = re.match(r"^([A-Z]+)\((-?\d+)/(-?\d+)\)$", spec)
    if m:
        pattern = m.group(1)
        n, k = int(m.group(2)), int(m.group(3))
        cut_fwd = len(pattern) + n
        cut_rev = len(pattern) + k
        etype = "IIS"
    else:
        pattern = spec.replace("^", "")
        cut_fwd = spec.index("^")
        cut_rev = len(pattern) - cut_fwd
        etype = "IIP"
    if cut_fwd < cut_rev:
        overhang = "5'"
    elif cut_fwd > cut_rev:
        overhang = "3'"
    else:
        overhang = "blunt"
    palindromic = reverse_complement_pattern(pattern) == pattern
    return {
        "pattern": pattern,
        "cut_fwd": cut_fwd,
        "cut_rev": cut_rev,
        "overhang": overhang,
        "overhang_len": abs(cut_fwd - cut_rev),
        "type": etype,
        "palindromic": palindromic,
        "site_len": sum(1 for ch in pattern if ch != "N"),
        "notation": spec,
        "isoschizomers": [],
        "methylation": "dam" if name == "DpnI" else "",
    }


ENZYME_DB: dict[str, dict] = {}
for _line in _RAW.strip().splitlines():
    _line = _line.strip()
    if not _line:
        continue
    _name, _spec = _line.split()
    ENZYME_DB[_name] = _parse_entry(_name, _spec)

# Expand only geometries representable by this digest engine: one cleavage
# pair, a known IUPAC recognition sequence, and bounded cut offsets.
from Bio import Restriction as _restriction, __version__ as _bio_version
from Bio.Restriction.Restriction_Dictionary import suppliers as _suppliers
for _enzyme in _restriction.AllEnzymes:
    # Modified-base dependence and overlapping ambiguous orientations need
    # richer models than a single ordinary recognition/cut pair.
    if str(_enzyme) in {"AbaSI","FspEI","LpnPI","MspJI","SgeI","McrBC","Mrr","EcoO157SI","AspBHI","SgrTI"}:continue
    if (_enzyme.fst5 is None or _enzyme.fst3 is None or _enzyme.scd5 is not None
            or _enzyme.scd3 is not None or set(_enzyme.site)-set(IUPAC_MAP)):
        continue
    _top,_bottom=_enzyme.fst5,len(_enzyme.site)+_enzyme.fst3
    if max(abs(_top),abs(_bottom))>100:continue
    _ename=str(_enzyme)
    if _ename not in ENZYME_DB:
        ENZYME_DB[_ename]=dict(pattern=_enzyme.site,cut_fwd=_top,cut_rev=_bottom,
            overhang="5'" if _top<_bottom else "3'" if _top>_bottom else "blunt",
            overhang_len=abs(_top-_bottom),type="IIP" if 0<=_top<=len(_enzyme.site) and 0<=_bottom<=len(_enzyme.site) else "IIS",
            palindromic=reverse_complement_pattern(_enzyme.site)==_enzyme.site,
            site_len=sum(c!="N" for c in _enzyme.site),notation=f"{_enzyme.site} [cuts {_top}/{_bottom}]",isoschizomers=[],methylation="")
for _ename,_entry in ENZYME_DB.items():
    _instance=getattr(_restriction,_ename,None)
    _entry["suppliers"]=[_suppliers[code][0] for code in getattr(_instance,"suppl",()) if code in _suppliers]
    _entry["source"]=f"Biopython {_bio_version} Bio.Restriction snapshot" if _instance else "Bundled recognition table"
    _entry["methylation"]={"DpnI":"requires Dam","MboI":"blocked Dam","DpnII":"blocked Dam","HpaII":"blocked CpG","SmaI":"blocked CpG"}.get(_ename,"not modeled")

# Type IIS enzymes commonly used for Golden Gate
TYPE_IIS = {n: e for n, e in ENZYME_DB.items() if e["type"] == "IIS"}

# Named enzyme sets used by the enzyme filter menus
ENZYME_SETS = {
    "All enzymes": lambda n, e: True,
    "6+ cutters": lambda n, e: e["site_len"] >= 6,
    "8+ cutters": lambda n, e: e["site_len"] >= 8,
    "Blunt cutters": lambda n, e: e["overhang"] == "blunt",
    "5' overhang": lambda n, e: e["overhang"] == "5'",
    "3' overhang": lambda n, e: e["overhang"] == "3'",
    "Type IIS": lambda n, e: e["type"] == "IIS",
    "Palindromic": lambda n, e: e["palindromic"],
}

# Frequently used cloning enzymes (shown first / by default)
COMMON_ENZYMES = [
    "EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "NotI", "SalI", "SpeI", "PstI",
    "KpnI", "SacI", "NcoI", "NdeI", "NheI", "BglII", "ClaI", "EcoRV", "SmaI",
    "ApaI", "AgeI", "AscI", "PacI", "SphI", "MluI", "BsaI", "BsmBI", "BbsI",
]


def enzyme_names(sorted_by_name: bool = True) -> list[str]:
    names = list(ENZYME_DB.keys())
    return sorted(names, key=str.lower) if sorted_by_name else names


def commercial_enzymes():
    """Availability in the installed Biopython/REBASE snapshot, within our DB."""
    from Bio import Restriction
    return {name for name in ENZYME_DB if getattr(getattr(Restriction,name,None),"suppl",())}


def nonredundant_enzymes(names):
    """Keep one representative for the same recognition AND cleavage geometry.

    Neoschizomers (different cuts) remain separate. This does not equate
    methylation response or supplier reaction conditions.
    """
    result=set();seen=set();preferred=set(COMMON_ENZYMES)
    for name in sorted(names,key=lambda n:(n not in preferred,n.lower())):
        enzyme=ENZYME_DB[name]
        key=(enzyme["pattern"],enzyme["cut_fwd"],enzyme["cut_rev"],enzyme.get("methylation",""))
        if key not in seen:result.add(name);seen.add(key)
    return result
