# Distribution preparation

The preview is an unsigned Windows x64 application folder. The current launcher
uses `dist/latest-build.txt`; keep the entire selected application folder together.
Do not distribute only the executable. No ZIP is generated automatically.
The independent 102-template feature catalogue is used by default on every
computer. Other application installations are never searched for feature data.
Compatible user-selected references can be opened explicitly; their import does
not grant redistribution rights in the contents.
New builds include `START HERE.txt` with a short tester walkthrough. Windowed
diagnostics rotate under `%LOCALAPPDATA%\GovindeGeneEditor\logs`, with a temporary
folder fallback, rather than writing beside the executable. This supports a
read-only application folder; it does not replace clean-machine installer tests.

`installer/GovindeGeneEditor.iss` is an Inno Setup 6 recipe for a per-user installer,
Start menu shortcut, optional desktop shortcut and standard uninstall. It requires
an independently installed Inno Setup compiler and a verified `BundleDir`. The
installer is not marked verified until it has actually been compiled and tested
on a separate Windows account or clean virtual machine. Neither that compiler nor
a code-signing certificate is currently installed in this workspace.

Before public release, arrange a code-signing certificate/Windows signing service,
sign the application and the compiled installer, timestamp the signatures, and
verify them on a clean Windows machine. No signing credentials are requested,
embedded or fabricated by the build scripts.

The application includes third-party components. MUSCLE/MAFFT binaries and
licenses are in `third_party`; MAFFT also includes its MSYS runtime. CRISPRscore
model data retains the Genentech MIT notice. Public vector templates retain
accession versions, original records, download URLs and SHA-256 values.
PyInstaller collects the Python dependency notices in the application folder.
Review the complete dependency inventory and applicable redistribution/source
obligations (including GPL components and bundled runtime components) before
publishing. Upstream source URLs alone are not a substitute for fulfilling any
obligation to provide corresponding source. The preview build is not a completed
legal/license audit or a signed public release.

Public GPL builds use GOVINDE_PUBLIC_BUILD=1. They exclude the ViennaRNA engine
and its dependency notice, and retain RNA editing and saved-structure viewing
with new folding unavailable. The local/full profile remains a private evaluation
configuration. Do not upload earlier full-profile binaries as the GPL candidate.
Project-authored source is GPL-3.0-or-later; third-party notices remain applicable.
See COPYRIGHT_NOTICE.txt and the public release preparation report for scope and
outstanding corresponding-source/provenance checks. A green functional test is
not legal clearance. Release preparation does not itself publish to GitHub.

Release checks must cover DNA/protein/RNA/alignment/trace saves and interrupted
recovery; all cloning source changes must invalidate proposed products. Run the
regression suite and packaged self-check, then verify actual native text rendering,
engine cancellation, file dialogs and high-DPI layouts. Laboratory outcomes and
full equivalence with SnapGene are not established by those checks.
