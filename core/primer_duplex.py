"""Literal base evidence for a primer footprint; never predicts or changes DNA."""
from dataclasses import dataclass
from .primers import reverse_complement


@dataclass(frozen=True)
class DuplexBase:
    base: str
    position: int | None
    template: str
    state: str


def primer_duplex(sequence, primer):
    """Return bases in ordered 5′→3′ orientation, including unpaired extensions.

    The template row is the complementary strand, read 3′→5′. Ambiguous
    bases are deliberately not reported as confirmed bonds.
    """
    oligo = primer.sequence.upper()
    start, end = getattr(primer, '_binding_range', (primer.start, primer.end))
    n = len(sequence)
    span = end - start
    if (not n or not 0 <= start < n or not 0 < span <= min(n, len(oligo))
            or primer.strand not in (1, -1)
            or (not sequence.is_circular and end > n)):
        raise ValueError('No valid primer footprint for duplex display')
    offset = 0 if getattr(primer, '_hybridization_kind', '3prime') == '5prime' else len(oligo) - span
    bases = []
    for i, base in enumerate(oligo):
        j = i - offset
        if not 0 <= j < span:
            bases.append(DuplexBase(base, None, '', 'unpaired'))
            continue
        position = (start + j if primer.strand == 1 else end - 1 - j) % n
        observed = sequence.seq[position].upper()
        if primer.strand == -1:
            observed = reverse_complement(observed)
        state = ('ambiguous' if base not in 'ACGT' or observed not in 'ACGT'
                 else 'match' if base == observed else 'mismatch')
        bases.append(DuplexBase(base, position, reverse_complement(observed), state))
    return tuple(bases)
