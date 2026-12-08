# Govinde Gene Editor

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
