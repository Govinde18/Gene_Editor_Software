"""Prepare an allowlisted source snapshot and draft metadata; never upload."""
import hashlib,json,re,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
FOLDERS=('core','ui','cloning','primer_design','restriction','smart_tools','checks','tests','assets','examples','docs','installer')
TOP=('main.py','build_app.py','build_windows.bat','run_windows.bat','run_mac_linux.sh',
     'requirements.txt','LICENSE','COPYRIGHT_NOTICE.txt','.gitignore')
SUFFIXES={'.py','.md','.txt','.json','.toml','.bat','.ps1','.sh','.iss','.svg','.ico','.png',
          '.gb','.gbk','.dna','.gge','.fasta','.fa','.ab1','.abi','.ggefeatures','.csv','.tsv','.R'}
SECRET=re.compile(rb'-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----|\bgh[pousr]_[A-Za-z0-9]{30,}\b|\bAKIA[A-Z0-9]{16}\b')


def prepare(destination=None):
    from core.release import VERSION
    destination=Path(destination or ROOT/'release/github-preview-81').resolve()
    if not destination.is_relative_to((ROOT/'release').resolve()):raise ValueError('Release output must stay inside this workspace/release')
    source=destination/'source';source.mkdir(parents=True,exist_ok=True)
    if any(source.iterdir()):raise ValueError('Use a fresh source snapshot destination; existing snapshots are not overwritten')
    paths=[ROOT/name for name in TOP]
    for folder in FOLDERS:
        paths.extend(p for p in (ROOT/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix in SUFFIXES
                     and not (folder=='docs' and p.suffix in ('.png','.svg','.ico')))
    for folder in ('third_party/common_features','third_party/crispr','third_party/notices/open-source-license-texts'):
        paths.extend(p for p in (ROOT/folder).rglob('*') if p.is_file())
    paths.extend([ROOT/'third_party/manifest.json',ROOT/'third_party/muscle/LICENSE'])
    manifest=[];findings=[]
    for path in sorted(set(paths)):
        relative=path.relative_to(ROOT);raw=path.read_bytes()
        if SECRET.search(raw):findings.append(dict(path=relative.as_posix(),reason='Potential credential/private-key marker'))
        target=source/relative;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw)
        manifest.append(dict(path=relative.as_posix(),bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
    if findings:raise ValueError('Potential credentials require review: '+json.dumps(findings))
    readme='''# Govinde Gene Editor

Independent desktop workbench for DNA, RNA and protein sequence editing,
annotations, primers, restriction analysis, cloning, gel simulation and alignment.

This is a research preview. It is not affiliated with or endorsed by SnapGene or
Dotmatics. Compatible `.dna` file import/export is partial; preserve originals.

## Run from source

Use Python 3.10 or newer, install `requirements.txt`, then run `python main.py`.
Read `docs/TESTER_CHECKLIST.md`, `docs/PUBLIC_RELEASE.md` and the capability limits.
Alignment engines can be obtained from their upstream distributors with
`python checks/fetch_alignment_engines.py`; downloads are checked against pinned
hashes. Engine binaries and local/private data are excluded from this source tree.

The default feature catalogue has 102 independent templates. No other application's
installed database is read automatically. RNA editing/saved structures work without
ViennaRNA; new RNA folding is not included in the public binary or requirements.

## License and distribution

Project-authored code is GPL-3.0-or-later; see LICENSE and COPYRIGHT_NOTICE.txt.
Third-party components, data and trademarks retain their own rights and notices.
Before redistributing binary builds, satisfy the exact-version corresponding-source
and notice obligations described in docs/PUBLIC_RELEASE.md. A generic license or
upstream URL alone is not a completed redistribution-compliance review.

Do not use this preview as your sole experimental record or for clinical decisions.
The computational models do not establish reaction yield or biological validation.
'''
    (source/'README.md').write_text(readme,encoding='utf-8')
    raw=(source/'README.md').read_bytes();manifest.append(dict(path='README.md',bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),release_specific=True))
    body='''Govinde Gene Editor is an independent research workbench, released as a GPL-3.0-or-later source preview.

This candidate retains .dna compatibility with original-byte preservation, uses 102 independent feature templates without searching other application installations, and includes sequence/primer/cloning/gel workflows. Public-build RNA editing and saved structures remain available; new RNA folding is not included.

Read the tester checklist and known limitations before using it. Gel conformation spacing and brightness are illustrative; computational tests do not establish experimental outcomes. No affiliation with or endorsement by SnapGene/Dotmatics is claimed.

Source-first release candidate. Windows binary publication remains pending exact-version corresponding-source, notice/runtime redistribution and asset/data-provenance review. This draft is not a legal-clearance certificate or a signed production release.
'''
    (destination/'release-body.md').write_text(body,encoding='utf-8')
    (source/'RELEASE_NOTES.md').write_text(body,encoding='utf-8')
    for name in ('RELEASE_NOTES.md',):
        raw=(source/name).read_bytes();manifest.append(dict(path=name,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),release_specific=True))
    receipt=ROOT/'validation/preview-81-release-summary.json'
    if receipt.is_file():
        report=json.loads(receipt.read_text(encoding='utf-8'))
        allowed=('version','validated_on','executable_sha256','source_tests','final_regression_tests','native_checks','packaged_checks','verified_modules','verified_resources','public_profile','windows_publication_ready','limits')
        (source/'VALIDATION.json').write_text(json.dumps({k:report[k] for k in allowed},indent=2),encoding='utf-8')
        raw=(source/'VALIDATION.json').read_bytes();manifest.append(dict(path='VALIDATION.json',bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),release_specific=True))
    (destination/'SOURCE_MANIFEST.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    metadata=dict(repository='Govinde18/Gene_Editor_Software',tag_name='v'+VERSION,name='Govinde Gene Editor '+VERSION,
                  draft=True,prerelease=True,published=False,source_files=len(manifest),source_bytes=sum(p['bytes'] for p in manifest),
                  credential_scan_findings=findings,source_snapshot=str(source.relative_to(ROOT)),
                  windows_candidate='dist/preview-0.9.0-81-public/GovindeGeneEditor',
                  windows_publication_blockers=['Corresponding-source package for bundled GPL/LGPL components and MSYS utilities','Verify runtime redistribution permissions and asset/data provenance'],
                  excluded=['.git history','.claude/.codex/.agents settings','.review and downloaded SpliceCraft source','private validation/logs','earlier builds','vendor executables/DLLs','ViennaRNA engine'])
    (destination/'release.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    return metadata


if __name__=='__main__':print(json.dumps(prepare(sys.argv[1] if len(sys.argv)>1 else None)))
