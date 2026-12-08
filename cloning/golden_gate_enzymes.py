"""Golden Gate geometries supported by the local single-cut Type IIS model.

Catalogue membership describes geometry, not a recommended reaction or buffer.
The curated starting list remains separate from the complete supported list.
"""
from restriction.enzyme_db import ENZYME_DB


def supported_enzymes():
    return {
        name: dict(pattern=e['pattern'], cut_offset=e['cut_fwd']-len(e['pattern']),
                   overhang=e['overhang_len'])
        for name,e in ENZYME_DB.items()
        if e['type']=='IIS' and e['overhang']=="5'"
        and e['overhang_len'] in (3,4) and set(e['pattern'])<=set('ACGT')
        and e['cut_fwd']>=len(e['pattern']) and not e.get('palindromic',False)
    }


GOLDEN_GATE_ENZYMES=supported_enzymes()
DEFAULT_GOLDEN_GATE_ENZYMES=('BsaI','BsmBI','BbsI','SapI','BspQI','PaqCI','AarI','Esp3I','BfuAI')


def normalized_settings(data=None):
    """Reject stale/invalid persisted names without ever selecting no enzyme."""
    data=data if isinstance(data,dict) else {}
    names=data.get('enzymes',DEFAULT_GOLDEN_GATE_ENZYMES)
    if not isinstance(names,(list,tuple)):names=DEFAULT_GOLDEN_GATE_ENZYMES
    names=list(dict.fromkeys(n for n in names if isinstance(n,str) and n in GOLDEN_GATE_ENZYMES))
    if not names:names=list(DEFAULT_GOLDEN_GATE_ENZYMES)
    default=data.get('default','BsaI')
    if default not in names:default='BsaI' if 'BsaI' in names else names[0]
    return dict(enzymes=names,default=default)
