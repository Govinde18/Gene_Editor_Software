"""Portable validated named restriction-enzyme selections."""
import json
from pathlib import Path
from restriction.enzyme_db import ENZYME_DB


def validate_set(name,names):
    if not isinstance(name,str) or not name.strip() or len(name)>80 or not isinstance(names,list) or not 1<=len(names)<=2000:
        raise ValueError("Choose a set name (1–80 characters) and at least one enzyme")
    if any(not isinstance(n,str) or n not in ENZYME_DB for n in names):raise ValueError("Set contains enzymes outside the supported catalogue")
    return name.strip(),sorted(set(names))


def load_set(path):
    p=Path(path)
    if p.stat().st_size>100_000:raise ValueError("Enzyme-set file is too large")
    data=json.loads(p.read_text(encoding="utf-8"))
    if data.get("format")!="gge-enzyme-set" or data.get("version")!=1:raise ValueError("Choose a Govinde enzyme-set JSON file")
    return validate_set(data.get("name"),data.get("enzymes"))


def save_set(path,name,names):
    from core.protein import _atomic_text
    name,names=validate_set(name,names)
    _atomic_text(path,json.dumps(dict(format="gge-enzyme-set",version=1,name=name,enzymes=names),indent=2))
