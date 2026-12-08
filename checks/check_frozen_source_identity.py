"""Compare bundled local bytecode with current source, ignoring file/line paths.

This reads PyInstaller archives without executing application code. It catches
stale PYZ modules even when the executable has the expected release version.
"""
import argparse,hashlib,json,types,marshal
from pathlib import Path
from PyInstaller.archive.readers import CArchiveReader


def canonical(value):
    if isinstance(value,types.CodeType):
        return dict(code=value.co_code.hex(),flags=value.co_flags,args=value.co_argcount,
            posonly=value.co_posonlyargcount,kwonly=value.co_kwonlyargcount,
            names=value.co_names,variables=value.co_varnames,free=value.co_freevars,
            cells=value.co_cellvars,constants=[canonical(v) for v in value.co_consts])
    if isinstance(value,bytes):return dict(bytes=value.hex())
    if isinstance(value,tuple):return dict(tuple=[canonical(v) for v in value])
    if isinstance(value,frozenset):return dict(frozenset=sorted([canonical(v) for v in value],key=lambda v:json.dumps(v,sort_keys=True)))
    if value is Ellipsis:return dict(ellipsis=True)
    if isinstance(value,complex):return dict(complex=repr(value))
    return value


def digest(code):return hashlib.sha256(json.dumps(canonical(code),sort_keys=True,separators=(',',':')).encode()).hexdigest()


def check(executable):
    root=Path(__file__).resolve().parents[1];archive=CArchiveReader(str(executable))
    pyz=archive.open_embedded_archive(next(name for name,entry in archive.toc.items() if entry[-1]=='z'))
    verified={};mismatches=[];absent=[]
    for folder in ('core','ui','cloning','primer_design','restriction','smart_tools'):
        for path in sorted((root/folder).rglob('*.py')):
            relative=path.relative_to(root).with_suffix('');parts=relative.parts
            if parts[-1]=='__init__':parts=parts[:-1]
            module='.'.join(parts)
            if module not in pyz.toc:absent.append(module);continue
            source=digest(compile(path.read_text(encoding='utf-8'),str(path),'exec',dont_inherit=True,optimize=0))
            frozen=digest(pyz.extract(module))
            if source!=frozen:mismatches.append(module)
            else:verified[module]=source
    entry_source=digest(compile((root/'main.py').read_text(encoding='utf-8'),'main.py','exec',dont_inherit=True,optimize=0))
    entry_frozen=digest(marshal.loads(archive.extract('main')))
    if entry_source!=entry_frozen:mismatches.append('main (entry point)')
    mandatory={'ui.cloning_panel','ui.cloning_workflow','cloning.golden_gate_scarless','core.golden_gate_workspace_smoke'}
    return dict(passed=not mismatches and mandatory<=verified.keys(),verified_modules=len(verified),entry_point_verified=entry_source==entry_frozen,entry_point_hash=entry_frozen,module_hashes=verified,mismatches=mismatches,unbundled_local_modules=absent,executable_sha256=hashlib.sha256(Path(executable).read_bytes()).hexdigest())


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('executable');parser.add_argument('--report',required=True);args=parser.parse_args()
    result=check(Path(args.executable));Path(args.report).write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='module_hashes'}))
    raise SystemExit(0 if result['passed'] else 1)
