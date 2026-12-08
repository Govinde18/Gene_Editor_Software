"""Verify concrete public-profile boundaries, not legal clearance."""
import json,sys,hashlib
from pathlib import Path
from PyInstaller.archive.readers import CArchiveReader
root=Path(__file__).resolve().parents[1]
folder=root/'dist/preview-0.9.0-81-public/GovindeGeneEditor';internal=folder/'_internal';checks=[]
profile=json.loads((internal/'release-profile.json').read_text(encoding='utf-8'));assert profile['profile']=='public-gpl';checks.append('public-gpl profile marker')
archive=CArchiveReader(str(folder/'GovindeGeneEditor.exe'));pyz=archive.open_embedded_archive(next(name for name,entry in archive.toc.items() if entry[-1]=='z'))
assert not any(name=='RNA' or name.startswith('RNA.') or name=='_RNA' for name in pyz.toc);checks.append('ViennaRNA Python module excluded from frozen archive')
assert not [p for p in internal.rglob('*') if p.is_file() and (p.name.lower().startswith('_rna.') or p.name.lower() in ('rna.dll','libRNA.dll','librna.dll'))];checks.append('ViennaRNA native engine excluded')
assert not list(internal.rglob('*.ftrs'));checks.append('no bundled annotated feature-reference database files')
notices=internal/'third_party/notices';inventory=json.loads((notices/'inventory.json').read_text(encoding='utf-8'))
assert 'ViennaRNA' not in {p['name'] for p in inventory};assert {'primer3-py','Python','pyinstaller','PySide6'}<={p['name'] for p in inventory};checks.append('public dependency notices exclude ViennaRNA and include Python/Primer3/Qt/build runtime')
for name in ('LICENSE','COPYRIGHT_NOTICE.txt'):
    assert (root/name).read_bytes()==(internal/name).read_bytes()
checks.append('project GPL text and copyright notice match source')
assert (notices/'open-source-license-texts/LGPL-3.0.txt').is_file();checks.append('supplemental LGPL text is present')
candidate=Path(sys.argv[1]) if len(sys.argv)>1 else root/'release/github-preview-81'
source=candidate/'source';manifest=json.loads((source.parent/'SOURCE_MANIFEST.json').read_text())
for row in manifest:
    path=source/row['path'];assert path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest()==row['sha256'],row['path']
assert not [p for p in source.rglob('*') if p.is_file() and (p.suffix.lower() in ('.exe','.dll','.pyd','.pfx','.pem','.key') or '.git' in p.parts or '.claude' in p.parts or '.review' in p.parts)]
checks.append('allowlisted source manifest matches files and excludes binaries/private metadata')
report=dict(passed=True,version=profile['version'],checks=checks,source_files=len(manifest),legal_clearance=False,
    windows_publication_ready=False,publication_blockers=['Complete corresponding-source package for bundled GPL/LGPL engines and MSYS utilities','Confirm runtime redistribution permissions and asset/data provenance'])
(root/'validation/preview-81-public-boundaries.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
