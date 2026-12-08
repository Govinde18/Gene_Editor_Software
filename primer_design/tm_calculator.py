"""Tm calculation: Wallace rule + SantaLucia 1998 nearest-neighbor."""

from __future__ import annotations
import math

# SantaLucia 1998 unified nearest-neighbor parameters (dH kcal/mol, dS cal/mol/K)
NN_PARAMS: dict[str, tuple[float, float]] = {
    "AA": (-7.9,  -22.2),  "TT": (-7.9,  -22.2),
    "AT": (-7.2,  -20.4),  "TA": (-7.2,  -21.3),
    "CA": (-8.5,  -22.7),  "TG": (-8.5,  -22.7),
    "GT": (-8.4,  -22.4),  "AC": (-7.8,  -21.0),
    "CT": (-7.8,  -21.0),  "AG": (-7.8,  -21.0),
    "GA": (-8.2,  -22.2),  "TC": (-8.2,  -22.2),
    "CG": (-10.6, -27.2),  "GC": (-9.8,  -24.4),
    "GG": (-8.0,  -19.9),  "CC": (-8.0,  -19.9),
}

# Initiation parameters (SantaLucia 1998)
INIT_AT = (2.3, 4.1)    # dH (kcal/mol), dS (cal/mol/K)
INIT_GC = (0.1, -2.8)

R = 1.987  # gas constant cal / mol / K


def tm_wallace(seq: str) -> float:
    """Simple Wallace rule: Tm = 2*(A+T) + 4*(G+C)  °C.
    Only reliable for primers <14 nt.
    """
    s = seq.upper()
    at = s.count("A") + s.count("T")
    gc = s.count("G") + s.count("C")
    return 2 * at + 4 * gc


def tm_nearest_neighbor(
    seq: str,
    na_conc: float = 0.05,       # mol/L  (50 mM Na⁺ typical)
    primer_conc: float = 500e-9,  # mol/L  (500 nM — standard PCR)
    mg_conc: float = 1.5e-3,     # mol/L  (1.5 mM Mg²⁺ typical)
    dntp_conc: float = 0.2e-3,   # mol/L  (0.2 mM TOTAL dNTPs)
) -> float:
    """Nearest-neighbor Tm with Biopython DNA_NN3 and Owczarzy correction 7.

    Concentrations are mol/L; primer_conc is total strand concentration.
    dntp_conc is TOTAL dNTP concentration (not concentration per nucleotide).
    Exact unambiguous DNA only. Self-complementarity is detected explicitly.
    """
    from Bio.SeqUtils import MeltingTemp as mt
    from core.sequence import normalize_dna, COMPLEMENT
    seq = normalize_dna(seq)
    if len(seq) < 2:
        return 0.0
    if set(seq) - set("ACGT"):
        raise ValueError("Nearest-neighbor Tm requires unambiguous A/C/G/T bases")
    if primer_conc <= 0 or min(na_conc, mg_conc, dntp_conc) < 0:
        raise ValueError("Primer concentration must be positive; salt concentrations cannot be negative")
    selfcomp = seq == seq.translate(COMPLEMENT)[::-1]
    concentration = primer_conc * 1e9
    result = mt.Tm_NN(seq, check=False, strict=True, nn_table=mt.DNA_NN3,
                     dnac1=concentration if selfcomp else concentration/2,
                     dnac2=0 if selfcomp else concentration/2, selfcomp=selfcomp,
                     Na=na_conc*1000, Mg=mg_conc*1000, dNTPs=dntp_conc*1000,
                     saltcorr=7)
    return round(result, 1)


def gc_content(seq: str) -> float:
    s = seq.upper()
    if not s:
        return 0.0
    return (s.count("G") + s.count("C")) / len(s) * 100


def tm_salt_adjusted(seq: str, na_conc: float = 0.05) -> float:
    """Basic salt-adjusted Tm (Wetmur 1991).
    Tm = 81.5 + 16.6*log10([Na+]) + 41*(GC/N) − 600/N
    Suitable for long oligos (>20 nt).
    """
    s = seq.upper()
    n = len(s)
    if n == 0:
        return 0.0
    gc = gc_content(s) / 100.0
    na = max(na_conc, 1e-6)
    return round(81.5 + 16.6 * math.log10(na) + 41 * gc - 600 / n, 1)
