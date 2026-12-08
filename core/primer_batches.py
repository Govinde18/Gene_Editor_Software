"""Prepare and add primer collections as one atomic document edit."""
from copy import deepcopy
from core.primers import Primer


def add_primers(engine,primers,locate=True):
    if engine.sequence is None:return 0
    prepared=[]
    for primer in primers:
        if len(prepared)>=1000:raise ValueError('Add no more than 1,000 primers per batch.')
        if not isinstance(primer,Primer):raise ValueError('The primer batch contains an invalid record.')
        p=deepcopy(primer)
        if not 8<=len(p.sequence)<=500 or set(p.sequence.upper())-set('ACGTNRYSWKMBDHV'):
            raise ValueError('Use 8–500-base DNA oligos with supported IUPAC letters.')
        p.sequence=p.sequence.upper()
        if locate and not p.is_bound:
            if engine.sequence.hybridization.get('enabled',False):
                from core.hybridization import relocate_primer
                relocate_primer(engine.sequence,p)
            else:p.locate(engine.sequence.seq,engine.sequence.is_circular)
        if not p.tm:p.compute_tm()
        prepared.append(p)
    if not prepared:return 0
    engine._change('primer',f'Added {len(prepared)} primers',lambda seq:seq.primers.extend(deepcopy(prepared)),max(0,prepared[0].start))
    return len(prepared)
