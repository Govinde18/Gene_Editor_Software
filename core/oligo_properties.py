"""Read-only full ordered-oligo properties, independent of stored binding Tm."""
from dataclasses import dataclass
from functools import lru_cache

MAX_ANALYZED_BASES=10_000

@dataclass(frozen=True)
class OligoProperties:
    tm: float | None
    gc: float | None
    reason: str=''

def oligo_properties(sequence):
    """Calculate for exact A/C/G/T; retain no cache entry for oversized input."""
    if len(sequence)>MAX_ANALYZED_BASES:
        return OligoProperties(None,None,'Full oligo analysis is limited to 10,000 bases')
    return _calculate(sequence.upper())

@lru_cache(maxsize=128)
def _calculate(sequence):
    if not sequence or set(sequence)-set('ACGT'):
        return OligoProperties(None,None,'Requires unambiguous A/C/G/T DNA')
    gc=(sequence.count('G')+sequence.count('C'))/len(sequence)*100
    if len(sequence)<2:return OligoProperties(None,gc,'At least two bases are needed for nearest-neighbor Tm')
    from primer_design.tm_calculator import tm_nearest_neighbor
    try:tm=tm_nearest_neighbor(sequence)
    except ValueError:return OligoProperties(None,gc,'Full oligo Tm is unavailable')
    return OligoProperties(tm,gc)
