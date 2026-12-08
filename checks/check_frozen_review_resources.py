"""Verify shipped review guides, examples and reference data against source."""
import argparse
import hashlib
import json
import re
from pathlib import Path


def check(folder):
    root = Path(__file__).resolve().parents[1]
    bundle = folder/'_internal'
    entries = []
    for name in ('assets', 'examples', 'third_party/common_features',
                 'third_party/muscle', 'third_party/mafft', 'third_party/crispr'):
        for source in sorted((root/name).rglob('*')):
            if source.is_file(): entries.append((source, source.relative_to(root)))
    build = (root/'build_app.py').read_text(encoding='utf-8')
    for name in re.findall(r'root / "(docs/[^"\n]+)"', build):
        entries.append((root/name, Path(name)))
    entries.append((root/'third_party/manifest.json', Path('third_party/manifest.json')))
    for source in sorted((root/'tests/fixtures').rglob('*')):
        if source.is_file(): entries.append((source, Path('reference')/source.relative_to(root/'tests/fixtures')))
    verified = {}; missing = []; mismatches = []
    for source, relative in entries:
        destination = bundle/relative
        name = relative.as_posix()
        if not destination.is_file(): missing.append(name); continue
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        if hashlib.sha256(destination.read_bytes()).hexdigest() != digest:
            mismatches.append(name)
        else: verified[name] = digest
    return dict(passed=bool(entries) and not missing and not mismatches,
                verified_files=len(verified), hashes=verified, missing=missing, mismatches=mismatches,
                scope='Guides explicitly bundled by build_app, generated review examples, assets, '
                      'common-feature provenance, bundled analysis-engine data and test reference fixtures.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('folder', type=Path)
    parser.add_argument('--report', required=True, type=Path); args = parser.parse_args()
    result = check(args.folder); args.report.write_text(json.dumps(result, indent=2))
    print({key: value for key, value in result.items() if key != 'hashes'})
    raise SystemExit(0 if result['passed'] else 1)
