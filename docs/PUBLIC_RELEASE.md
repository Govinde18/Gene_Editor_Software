# Public release candidate

Target: https://github.com/Govinde18/Gene_Editor_Software
Proposed tag: `v0.9.0-preview.81` (pre-release).

Project-authored application source is GPL-3.0-or-later. See LICENSE and
COPYRIGHT_NOTICE.txt; separately identified components retain their own terms.
This is an independent application. Compatibility with .dna documents is not
affiliation with, endorsement by, or complete equivalence to SnapGene/Dotmatics.
Required file signatures and existing native metadata keys remain unchanged.

The public build uses 102 independently sourced feature templates by default.
It never searches another application installation for reference data. Open
Library accepts an explicitly chosen compatible reference; the user must have
the necessary rights in its contents. The previous installed-reference database
integration and its UI controls have been removed.

The public binary excludes ViennaRNA, including its Python/native engine and
notice directory. RNA editing and viewing saved structures remain available;
new RNA structure prediction is disabled. Earlier private/full binaries must not
be uploaded as this GPL candidate. No MIT-only licensing claim is made.

## Rebuild

Use a Windows x64 Python environment, install requirements.txt and PyInstaller,
then run checks/fetch_alignment_engines.py to obtain the pinned alignment engines
if they are absent. Those engines retain their upstream licensing obligations.
Run build_windows.bat, or set GOVINDE_PUBLIC_BUILD=1 before running build_app.py.
Public is the builder's default. GOVINDE_ACTIVATE_BUILD remains 0 until checks pass.
Build support requires the current Microsoft Visual C++ x64 runtime. Consult
upstream instructions to rebuild the third-party wheels, Qt/PySide and engines;
the application's build script is not a rebuild recipe for all of those projects.

## Publication gate

The local release candidate contains a source manifest, proposed release text,
dependency notices and validation receipts. Preparing it does not upload code or
create a public GitHub release. The target repository is public and empty;
initializing a branch would make its contents publicly accessible immediately.

Before publishing binaries, complete the exact-version corresponding-source
package for GPL/LGPL components and bundled MSYS utilities, verify attribution
and original asset/data provenance, and check binary redistribution permissions
for included runtimes. Upstream URLs or generic license texts alone are not a
substitute for satisfying all applicable source and notice obligations.
Keep original development records; do not rewrite them to conceal provenance.

The publisher must confirm rights in the original application/contributions and
any employer/university work. Automated packaging checks do not provide legal
clearance, a patent search, signing, or clean-machine validation. The candidate
remains an unsigned research preview with documented computational limitations.

Release status must distinguish technical validation from outstanding publication
checks. Publish only the reviewed allowlisted source snapshot and the matching
public-profile build; never upload the entire working folder or private .git history.
