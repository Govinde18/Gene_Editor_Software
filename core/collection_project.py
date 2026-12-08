"""Portable, reviewed multi-document collections without external file links."""
from pathlib import Path
import json
from core.sequence import Sequence
from core.protein import ProteinRecord,_atomic_text


def validate_collection(value):
    if not isinstance(value,dict) or value.get('format')!='gge-collection' or value.get('version')!=1:raise ValueError('Choose a Govinde collection')
    entries=value.get('entries')
    if not isinstance(entries,list) or not 1<=len(entries)<=100 or len(json.dumps(value,allow_nan=False))>30_000_000:raise ValueError('A collection holds 1–100 documents within 30 MB')
    for e in entries:
        if not isinstance(e,dict):raise ValueError('Invalid collection entry')
        if not isinstance(e.get('record'),dict):raise ValueError('Invalid collection record')
        if e.get('kind')=='dna':Sequence.from_dict(e['record'])
        elif e.get('kind')=='protein':ProteinRecord(**e['record'])
        elif e.get('kind')=='rna':
            from core.rna import RNARecord
            RNARecord.from_dict(e['record'])
        elif e.get('kind')=='alignment':
            from core.alignment_io import validate_alignment
            validate_alignment(e['record'])
        else:raise ValueError('Unsupported collection document kind')
        if e.get('construct_history'):
            from core.experiment_history import validate_history
            validate_history(e['construct_history'])
    return value


def load_collection(path):
    p=Path(path)
    if p.stat().st_size>30_000_000:raise ValueError('Collection exceeds 30 MB')
    return validate_collection(json.loads(p.read_text(encoding='utf-8')))


def save_collection(path,entries):
    data=validate_collection(dict(format='gge-collection',version=1,entries=entries))
    _atomic_text(path,json.dumps(data,ensure_ascii=False))
