"""Versioned, lossless application document format."""
import json
from ..sequence import Sequence, normalize_dna

def read_project(path):
    with open(path, encoding="utf-8") as stream:
        data = json.load(stream)
    if data.get("format") != "govinde-gene-editor" or data.get("version") != 1:
        raise ValueError("Unsupported Govinde document format")
    seq = Sequence.from_dict(data["sequence"])
    if data.get('construct_history'):
        from core.experiment_history import validate_history
        seq._saved_provenance=validate_history(data['construct_history'])
    seq.seq = normalize_dna(seq.seq)
    return seq, data.get("history", [])

def write_project(seq, path, history,construct_history=None):
    with open(path, "w", encoding="utf-8") as stream:
        json.dump({"format": "govinde-gene-editor", "version": 1,"construct_history":construct_history or getattr(seq,'_saved_provenance',{}),
                   "sequence": seq.to_dict(), "history": [
                       {"kind": h.kind, "description": h.description,
                        "position": h.position, "timestamp": h.timestamp,
                        "undone": h.undone} for h in history]}, stream, ensure_ascii=False, indent=2)
