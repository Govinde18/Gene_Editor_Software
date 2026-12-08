# Govinde Gene Editor preview release

The local launcher selects **0.9.0-preview.81**, validated on 8 December 2026.

This independent GPL-3.0-or-later source preview retains compatible .dna import/export, required signatures and unchanged-original preservation. Public file selectors use neutral DNA-document labels; About states non-affiliation with SnapGene/Dotmatics. No code or assets from the reviewed SpliceCraft repository were incorporated. Its source remains outside the release snapshot.

Common-feature detection now always starts with the 102 independent templates. Automatic installed-database discovery and its UI checkbox have been removed. User-selected annotated references can still be imported explicitly, with source identity retained. This reduces coverage from the previous development configuration that depended on an installed proprietary reference.

The public-profile executable excludes ViennaRNA Python/native code and its notice directory. RNA editing and existing saved structures remain available; new folding is unavailable. Earlier local/full builds remain in their original folders. Public builds include project GPL/copyright notices, dependency notices and supplemental GPL/LGPL texts. A separate allowlisted source snapshot excludes private settings, Git history, prior builds, vendor executables/DLLs, validation logs and downloaded third-party review code. No ZIP is generated automatically.

Validation: 385 focused source tests, 29 final regressions, six native branding/library/RNA/protein checks and 325 packaged checks passed. The final frozen executable matches 272 production modules plus main and 194 resources. Public-boundary checks confirm engine exclusion, project notices, no bundled .ftrs database and source-manifest integrity. Two earlier packaged-test failures are retained separately: the protein-map check now forces paint before reading hit geometry; the enzyme-copy check waits for exact native clipboard contents, retaining its scope/content assertions.

Source-only preview publication to Govinde18/Gene_Editor_Software was authorized. Windows binary publication remains blocked on the corresponding-source package for bundled GPL/LGPL components/MSYS utilities, runtime redistribution permissions and asset/data provenance review. This technical validation is not legal clearance, signing or clean-machine verification. See [Public Release](PUBLIC_RELEASE.md).

## Preview 80 notes


The launcher selects **0.9.0-preview.80**, validated on 6 December 2026.

Selecting a circular DNA source without active restriction cutters now displays an illustrative supercoiled band, preserving the true plasmid length. Plasmid isolation is a new lane preparation option showing supercoiled, linear and nicked/open-circular monomers. Plasmid Forms enables an optional supercoiled dimer and adjusts illustrative mobility ratios and relative brightness. A dimer uses twice the true monomer length. Equal-length conformers remain separately drawn, selectable and labelled; clicking a band selects its actual form, rather than selecting the first result with that bp count. Form settings survive Save Gel/reopen. Real digest and PCR products keep their existing linear-DNA behavior. Linear sources cannot be treated as circular plasmid-isolation mixtures.

The default ordering follows NEB's qualitative guidance: supercoiled usually faster than linear, nicked/open circular slower. Actual positions depend on buffer, agarose, field, dye and superhelicity. Default ratios and brightness are explicitly illustrative choices, not NEB measurements, fitted physical coefficients, calibrated SnapGene behavior, or predictions of isolation composition/yield. Linear measured standards do not become circular calibration when a display ratio is applied. The lane note, footer, tooltips, form editor and exported fragment list make this distinction. See [Gel Simulation](GEL_SIMULATION.md) for provenance, numerical defaults and limitations.

Validation: 237 focused source tests, 30 native gel/main-window/form-editor checks with ten captures, and 325 packaged desktop checks passed. The packaged process exited 0 outside the application directory with a minimal Windows PATH. The executable matches 271 production modules plus main and 194 resources. Checks include visible uncut bands, distinct conformation selection, optional dimers through the actual form editor, settings round-trip, digest length conservation, PCR tail inclusion and source preservation. The previous validated build is retained; no ZIP is generated automatically.

Gel settings require explicit Save Gel. Topology-specific experimental calibration, automatic gel-session recovery, signing, installer and clean-machine verification remain outstanding.

## Preview 79 notes


The launcher selects **0.9.0-preview.79**, validated on 6 December 2026.

The Gel tab now opens a source-aware workspace based on the supplied gel tutorial references. A grayscale gel, lane/fragment list and lane controls sit beside an annotated Map/Sequence/Enzymes/Features/Primers preview. Each lane can use its own open/imported DNA source, up to four cutters, saved/pasted PCR primers, uncut linear DNA or manual sizes. Primer map labels fill the ordered oligo fields. Enzyme clicks select cutters; Shift-click adds them. Bands highlight source regions. Duplicate, Clear, Move, Apply to All, configurable lane count, custom markers, inverted display, clipboard images/lists and PNG/SVG/PDF export are available. The existing batch comparison remains in Digest Comparison.

Agarose now changes migration distances. Run time has a vertical slider; Gel Properties contains field strength, buffer and gel length. The published vWBR linear-dsDNA estimate uses physical distance units rather than rescaling to whichever ladder is selected. Measured standards override the estimate and lock their conditions, with no extrapolation. Out-of-gel products are reported. Uncut circular DNA is listed by true size but is not plotted at an invented linear equivalent: a topology-specific measured model remains outstanding. Brightness/diffusion and reaction yield are not experimentally predicted.

Gel calculations run in a cancellable local process. Edits clear stale bands, and obsolete results are rejected. Version-2 .ggegel saves retain bounded annotated source snapshots, lane preparation, ladder and conditions; products are recalculated when reopened. Version-1 manual gels remain readable. Save Gel is explicit; saving a DNA document alone does not save the gel workspace. Automatic gel-session recovery remains outstanding. Source DNA and annotations are unchanged by the gel workflow.

Validation: 230 distinct focused source regressions, 21 native gel/main-window checks, five desktop captures and 322 packaged checks passed. The actual packaged process exited 0 outside the application directory with a minimal Windows PATH. Its executable matches 271 production modules plus main and 194 bundled resources. Desktop checks cover digest length conservation, PCR tails, map primer picking, band-region selection, file round-trips, stale-result rejection, measured interpolation and source preservation in light/dark themes. See [Gel Simulation](GEL_SIMULATION.md) for use, model equations, provenance and limitations.

No ZIP is generated automatically. Full SnapGene equivalence, signing, installer and clean-machine checks remain outstanding.

## Preview 78 notes


The launcher selects **0.9.0-preview.78**, validated on 6 December 2026.

Feature review now opens in a compact layout with more space for Map/Sequence inspection. Search Options expands the matching/reference controls; Library holds library-management actions; Full descriptions restores feature types, DNA scores and longer source notes. Names use compact rows with full hover text. Display changes retain the selected proposal, DNA reading context and checked additions.

Multi-document review uses the same available libraries and exact-protein option. It adds result filtering (Ctrl+F), explicit checked/hidden counts, recommended visible selection, read-only source details, progress, cancellation and Close. All proposals start unchecked. Short motifs and overlapping alternatives require individual review; late results from changed or closed sources are rejected. Applying checked annotations retains separate Undo per affected document. New documents without a file path show Unsaved. Short document lists leave more room for annotation results.

Reference loading uses a two-entry content-checked memory cache; open-library edits cannot change cached references, and changed source bytes are reloaded. The checked 1,530-template reference loaded in approximately 0.10–0.11 seconds on warm loads in the native review. This is a measurement on the development computer, not a guarantee on other hardware. Table check indicators now use consistent, readable light/dark artwork.

Validation: 261 focused source tests, 36 native annotation/cloning/review checks, five native review captures, eight main-sequence/cloning-preview captures, 5,780 reference extraction cases and 312 packaged checks passed with actual exit code 0. The final executable matches 268 production modules plus main and 193 resources. The separate frozen-worker check retained CMV, Kozak and NeoR/KanR detection with all 1,530 available templates. The generic portable check ran outside the application directory with a minimal Windows PATH. Initial failure evidence for the previous default-description test expectation is retained; that test now enables Full descriptions before checking resizable notes, with its assertions intact.

The independent catalogue remains 102 templates. The larger installed reference is read locally, not bundled into shared application builds. The generic self-check uses reproducible generated references; actual installed-reference coverage was checked separately. No ZIP is generated automatically.

See [Common Features](COMMON_FEATURES.md) for review controls and reference availability and [distribution requirements](DISTRIBUTION.md) before sharing. Full SnapGene equivalence, signing, installer and clean-machine checks remain outstanding.

## Earlier preview notes

The notes below retain the historical development record. Their version-specific
candidate/launcher statements describe those earlier checkpoints, not the current
launcher selection above.

Preview.53 updates the shared graphics and presentation: original scalable line
icons, neutral restriction labels, flat underlined tabs, neutral tab-close SVGs,
consistent UI/table fonts and compact toolbar spacing. Standalone and cloning
Map/Sequence previews place display controls at the upper right. Main documents
continue to reuse their existing top navigation controls.

View → Toolbars (also available by right-clicking the toolbar) offers Icons and
Text, Icons Only, Text Only and Use Small Size. View → Reduce Motion disables
map easing, sequence flashes and animated primer disclosure. Appearance options
persist globally, while biological records and selections are retained. See
[presentation details and limits](PRESENTATION_GUIDE.md).

Preview.52 corrects shortcut conflicts against the installed Windows SnapGene
Viewer and adds focus-aware clipboard and navigation commands. Ctrl+T adds a
feature, Ctrl+R adds a primer, Ctrl+E chooses enzymes, and Ctrl+Shift+F searches
annotations. The six primary views use Ctrl+1…6 in their familiar order. Editing
uses F2; creating an empty app tab uses Ctrl+Alt+N. Menu/toolbar clipboard and
print buttons now share their underlying actions.

Cloning shortcuts stay within the current workflow's vector/fragment/product
tabs and their available Map/Sequence/Features/Primers views. Read-only previews
cannot paste into hidden source DNA. Text inputs and primer tables retain local
copy/undo behavior. Feature-table Copy includes selected visible cells. Help →
Keyboard Shortcuts is searchable and lists installed menu bindings. See
[shortcut details and remaining differences](KEYBOARD_SHORTCUTS.md).

Preview.51 adds a live primer/template duplex to Add/Edit Primer. Matching bases
align with the complementary template; unpaired extensions and mismatches appear
above them. Site navigation includes both strands. Minimum 3′ match and optional
single isolated mismatch controls apply to this preview; no Tm filter is used.
New/changed oligos save the shown footprint, while browsing an unchanged saved
primer preserves its primary site. Changed template DNA/topology blocks saving.

Sequence tracks now show primer nucleotides, raised extension labels and mismatch
bases; clicking these selects the footprint. Long tails are abbreviated on the
track, with the full ordered oligo in the tooltip/editor. Circular-origin parts
do not duplicate bases. Light and dark appearances are supported.

This is a bounded literal duplex display, not SnapGene's full thermodynamic
alignment implementation. Gaps and ambiguous-base binding prediction remain
unsupported. Automatic document tracks still follow the document's hybridization
criteria, which can differ from the input preview. Computational matches do not
establish experimental specificity or yield.

Reference: [SnapGene primer/template duplex documentation](https://support.snapgene.com/hc/en-us/articles/10383742301716-Show-Full-Structures-for-Primer-Template-Duplexes).

Prepared for evaluation on 23 November 2026. This build is an independent sequence
workbench preview. It is not a complete SnapGene mirror or a claim of lossless
SnapGene compatibility.

## Changes for testers

- All eight cloning methods share compact Vector/Fragment/Product stages and
  linked Map/Sequence inspection. Sequence previews are created when first opened,
  with familiar track controls, translations, Find, Go To and Copy. They use
  independent display copies and cannot edit source DNA. Selecting a contiguous
  source region sets supported cloning coordinates; product inspection preserves
  assembly readiness.
- A method selector replaces the crowded row of eight method tabs. Actions groups
  the supported cloning families and opens the existing dedicated workspaces;
  PCR is available with Ctrl+D. Read-only source previews and product-junction
  inspection have distinct guidance. Compound source features require an explicit
  contiguous region before they define cloning coordinates.
- Existing main-view placements follow the installed SnapGene Viewer reference.
  This update improves supported cloning UI consistency; it does not establish
  pixel-identical appearance or complete feature parity with SnapGene.

- PCR searches now run in a cancellable local background process. A Products tab
  compares compatible site pairs by size, binding regions, annealed Tm, unmatched
  prefixes and origin crossing. Table and dropdown selections stay synchronized;
  repeated sites are not selected automatically.
- Binding evidence shows each full ordered oligo, annealed suffix and oriented
  reference. Copy Evidence includes source/product hashes. Native products retain
  this evidence and feature-review warnings in metadata and readable Notes. Ambiguous product bases are retained,
  with product GC/Tm and melt estimates unavailable. FASTA export writes atomically
  and reports write errors; FASTA does not carry native evidence metadata.

- Primer Database → View Last Annotation Review reopens the last saved annotation
  snapshot, including ordered oligos, annealed segments, unmatched prefixes,
  mismatch positions and saved Tm estimates. It is read only and never reapplies
  annotations. Navigation is available only in the original current DNA tab with
  matching sequence, topology and stored reference letters.
- The viewer distinguishes changed reference DNA, missing primer annotation keys
  and an unavailable source. Copy Selected Evidence and TSV export preserve these
  distinctions. Invalid/oversized snapshots require a new search, rather than
  guessing missing evidence. An unchanged source is cached during idle refresh.

- Primer Database → Annotate Selected now offers full-length exact and 3′-anchored
  searches. Annealed length, unmatched 5′ prefix, mismatch count and annealed Tm
  appear beside each site. Optional single-internal-mismatch and minimum-Tm
  controls have explicit limits. A reference comparison shows ordered-oligo
  mismatch positions; tailed/mismatched sites start unchecked.
- Search criteria changes cancel the background search and invalidate old results.
  Checked-site annotation and its latest review snapshot form one undoable edit.
  Native saves/recovery keep the source hash, selected sites and search criteria.

- PCR now lists compatible binding-site pairs with coordinates, product lengths
  and origin-crossing labels. Multiple predictions require an explicit selection.
  Unmatched 5′ prefixes are incorporated; Tm uses the annealed segment. Inputs
  or template changes invalidate the preview and output. Compound feature parts
  are remapped; features with unsupported positional qualifiers are omitted with
  a review warning. Product native metadata retains the selected sites.
- Alignment blocks can fit the window or use 40/60/80/120 columns. Resize is
  debounced, selection coordinates survive reflow, and native saves/recovery keep
  the width choice. Page size remains 400 columns.

- Alignment column edits now move saved quality arrays and source-position tracks
  with the sequences. Contig evidence retains input-call positions through quality
  trimming and reverse orientation. The alignment inspector shows known/unknown
  Phred values, original input positions and optional low-quality marking.
- Stockholm file/sequence/column annotations and aligned FASTA descriptions survive
  supported native/interchange paths. Structure/tree markup is flagged for review
  after row/column edits. Formats that omit stored evidence require an export review.
- Older native files with valid sequences but inconsistent optional metadata can
  open as separate unsaved recovered copies. Unverified evidence is kept as text;
  quality or coordinate assignments are not guessed, and source files are preserved.

- Protein domains preserve separated `join`/`order` segments and imported uncertain
  locations through native and GenPept saves. Maps show gaps; domain selection and
  Copy include only annotated residues. Feature editing supports segment lists;
  changed coordinates invalidate archived uncertainty. Evidence PDFs list the
  actual segments, rather than an enclosing range.
- Primer Database annotation now opens a background site-by-site review with
  binding regions, circular-origin wraps, strand and estimated Tm. Check which
  sites to add; missing/ambiguous primers and duplicates are reported explicitly.
  Changed or closed target documents cannot receive an outdated preview. Label
  filtering and updates to a full library retain their expected results.

- Expanded local MSA engines/protein domains, trace editing/recovery, read assembly,
  circular and whole-plasmid verification, annotated MultiSite LR proposals,
  multi-codon silent editing, a shared primer database, scoped CRISPR models,
  accession-only NCBI import, safer GenBank metadata preservation, bulk annotation
  review, combined map/sequence views and complete evidence PDFs. See the
  [expansion guide](EXPANSION_GUIDE.md) for locations, bounds and validation scope.

- Native DNA saves and recovery retain reading frames, ORF/genetic-code options,
  track visibility, colours, line width, searches, map switches, enzyme selections
  and read-review filters. Display-only changes do not mark DNA as biologically
  edited. Use Save to a native .gge file to keep them for ordinary reopening.


- Alignments are now managed documents: exact gapped/ungapped navigation, coloured
  pages, native saves, Save All, close cancellation, undoable row names/column trims,
  recovery and document-name search. Calculated MSAs can open as independent
  alignment documents. These operations preserve an existing alignment rather than
  recalculating it; source-format annotations remain subject to interchange limits.


- Added measured gel calibration/saved scenes, linked construct snapshots,
  native alignment/context recovery, portable mixed-document collections, indexed
  and unsaved-buffer search, additional interchange formats, dedicated RNA folding,
  and vector/paginated publication output. See [workspace guide](WORKSPACE_GUIDE.md)
  for model assumptions, preservation guarantees and limits.


- Added bounded TA/GC, declared chemistry, PCR/mutation proposals, silent site
  editing, Primer3 thermodynamics, expanded supported enzymes/custom sets, reviewed
  motif annotations with similarity detection, and explicit translation exceptions.
  Read the [molecular guide](MOLECULAR_GUIDE.md); these are not unrestricted reaction
  chemistry or complete SnapGene equivalence. Gel count refreshes now avoid repeated
  digest calculations, and cloning controls share catalogue models.


- Expanded cloning workspaces: exact per-junction homology, vector PCR, NEBuilder
  HiFi, Golden Gate primer design and imported measured-count assessment, selected
  restriction-fragment ligation, annotated canonical Gateway BP/LR and prepared-end
  TOPO. See [cloning guide](CLONING_GUIDE.md) for explicit input/end conventions
  and remaining method limits.


- Background project search across saved DNA/protein documents and DNA collections;
  linked results, CSV/JSON export, skipped-input reporting, and file-fingerprint/
  unsaved-buffer guards to prevent navigation with stale coordinates.

- Whole-document reverse-complement and circular start changes with original/result
  maps, complete coordinate remapping for supported annotations/primers/colours,
  coding-sequence preservation, and exact undo/redo. Complex embedded positional
  qualifiers are rejected rather than guessed. Textual coordinate notes are unchanged.

- Project-side unsaved banner, Save All, and a review list for modified DNA and
  protein documents. Canceling a save leaves remaining documents open and dirty.
- Sequence feature double-click editing; feature/primer annotation deletion with
  undo. Typing, paste and cut require an explicit DNA-base selection rather than
  an active annotation selection.
- Imported .dna and GenBank originals are protected. The first Save suggests a
  new native .gge file. Save As/export over the imported original is blocked.
  Separate .dna or GenBank exports are supported within the documented subset.
- About identifies the preview version. Help provides capabilities/limitations
  and local clipboard support information without personal file paths.
- Windows executable version information identifies this preview build.
- The workspace launcher follows `dist/latest-build.txt`, atomically updated after
  a successful build, so a later source rebuild is selected instead of an older folder.

## Evaluate before broader publication

Use synthetic and approved test files with independently known outputs. Check
file round trips, annotations/primer coordinates, cloning junctions and read
alignment behavior in the workflows you intend to advertise. Compare supported
outputs with your expected reference results; passing the included regressions
does not establish comprehensive equivalence or experimental performance.

The detailed scope is in [FEATURE_COVERAGE.md](FEATURE_COVERAGE.md). Major gaps
include full cloning chemistry and unrestricted kit architectures, bundled
empirical ligation data, trace re-basecalling, interpretation of opaque SnapGene
packets and exhaustive repeat-aware mapping. Local linked construct history
is available with the bounds described in the workspace guide.

Distribution is currently a Windows one-folder app. Keep the executable and
`_internal` together. Installer/signing, broad Windows compatibility testing,
dependency/license review and an independently reviewed biological benchmark
set remain release tasks. No external publication or installer deployment is
performed by this build process.

The added ViennaRNA dependency includes its own copyright and redistribution
terms; its bundled license requires author credit and restricts fee-based
redistribution. Review those terms before commercial distribution. The app-local
Microsoft C++ runtime is kept consistent across bundled libraries; redistribution
is subject to [Microsoft's runtime terms](https://learn.microsoft.com/en-us/cpp/windows/redistributing-visual-cpp-files).

## Report problems

Use Help → Copy Support Information. Include the action, expected result,
observed result and a synthetic reproducing file if available. Avoid including
private research sequences in public issue reports.

## Preview.17: assembly boundary review

- Select a junction row to inspect its exact product coordinates in Sequence view;
  Previous/Next cycles through boundaries. Choose 5–100 flanking bases and copy
  the selected context with the product fingerprint and model evidence.
- All eight supported cloning planners supply explicit boundary metadata. Circular
  closure selects two sequence blocks without duplicating bases in short products.
  Shared-homology boundaries describe the planner convention, not a uniquely known
  biochemical crossover. Legacy proposals without coordinates remain viewable
  without guessed positions.
- Native product saves and recovery retain boundary metadata. Product Notes include
  readable contexts. Changed source DNA or product letters invalidate navigation
  and assembly readiness. Display-only flank changes preserve the proposal.
- This adds product inspection; it does not add reaction-success prediction or
  establish full SnapGene equivalence.

- Final verification: 423 regression tests across 44 modules, 114 packaged checks,
  4 native junction display checks (light/dark), 3 live desktop observations,
  14 broader UI checks and 4 core checks passed. The packaged app was launched
  and left ready; the launcher now targets preview.17. Report:
  `validation/preview-17-release-summary.json`.

## Preview.18: reopen saved assembly junctions

- Actions → Assembly Junction Review opens boundary evidence retained in native
  assembly products. Linked Map/Sequence views, a boundary table, Previous/Next
  and 5–100 bp flanks support inspection after saving and reopening a construct.
- The review uses an independent, read-only snapshot. Show in Document selects
  the matching junction context in the original DNA tab, including circular
  origin blocks and deferred large-sequence layouts. Inactive/closed tabs and
  changed DNA/topology block document navigation.
- Copy Junction and Export Review retain coordinate conventions, product hashes,
  model evidence and current navigation status. Historical evidence remains
  available when the document changes. Text export is atomic and reports errors.
- Missing or inconsistent metadata is rejected without guessing boundary positions.
  Products with no inter-fragment junctions show an explicit empty state.
  This is saved coordinate review, not read-based junction verification or a
  reaction-success prediction.

- Final verification: 430 regression tests across 45 modules, 116 packaged checks,
  4 native saved-review display checks (light/dark), 3 live desktop observations,
  14 broader UI checks and 4 core checks passed. Initial opening now positions
  the selected boundary after layout so circular-origin bases stay visible.
  Preview.18 was launched and the launcher updated. Report:
  `validation/preview-18-release-summary.json`.

## Preview.19: discover and filter saved junction reviews

- Native assembly products expose a Junctions button beside the document view
  controls. Its count reflects saved boundaries. Ordinary documents keep the
  button hidden; stale/invalid coordinates disable it. Undo restores access
  when it restores matching DNA. The Actions menu entry remains available.
- A fragment-name/evidence filter shows the matching junction count. Previous/Next
  cycles through visible rows. No matches clears old DNA/annotation selections
  and disables selected-junction copy/navigation; clearing the filter restores
  the list. Matching is case-insensitive and does not alter saved evidence.
- Export Review still includes all saved junctions, as stated in its tooltip.
  Historical evidence remains readable after source changes; navigation remains
  restricted to matching DNA/topology in the original document.
- This release improves discovery and navigation. No reaction models or coordinate
  conventions have changed, and no new biological validation is claimed.

- Final verification: 44 focused tests across four modules, 118 packaged checks,
  4 native display checks, 3 live desktop observations and 14 broader UI checks
  passed. The prior full-suite baseline is preview.18 (430 tests); the entire
  suite was not repeated for this scoped UI change.
- An initial packaged inspector test failed because an inspector-only call did
  not update selected-column controls before deferred layout. The mismatch was
  reproduced on generated data; the harness now uses ordinary column selection,
  with an added reflow regression test. Alignment evidence/scoring code is unchanged.
- Preview.19 is the launcher target. A generated native demo and its read-only
  review were opened for desktop verification; no research files were opened.
  Report: `validation/preview-19-release-summary.json`.
- Remaining UI priority: crowded enzyme labels on small, densely cut maps.

## Preview.20: dense enzyme-map readability

- Circular outer labels now occupy side columns outside feature and primer tracks.
  At the default zoom the map reserves horizontal label space; zoom/pan remain
  available. Columns stack within the viewport and explicitly report overflow.
  This addresses label rectangles that previously avoided one another but could
  still overlap feature arcs near the poles.
- Every displayed cut keeps its marker when its label is omitted. Hovering a
  label or marker shows complete enzyme aliases and the cut coordinate. Clicking
  either navigates to the recorded cut, rather than estimating a position from
  the label's displaced angle. Linear labels support the same hover/navigation.
- Long labels shorten names first and retain the coordinate suffix where space
  permits. Old hit regions are cleared when the source, sites or view changes.
  Cut calculations, enzyme selection and biological sequence data are unchanged.
- Extreme zoom/pan can move geometry outside the viewport. The overflow policy
  hides text instead of forcing it across DNA tracks; the Enzymes table remains
  the complete list. This does not guarantee every label is simultaneously shown.

- Final verification: 36 focused tests across four modules, 120 packaged checks,
  4 native display checks and 14 broader UI checks passed. Three live desktop
  observations confirmed clear label columns, BglI (13) navigation to position
  13, and restoration of Map view. The generated demo remains open.
- The prior full-suite baseline remains preview.18 (430 tests); the entire suite
  was not repeated for these display/navigation changes. Preview.20 is now the
  launcher target. Report: `validation/preview-20-release-summary.json`.

## Preview.21: sequence enzyme lanes and overflow review

- Sequence enzyme label lanes now use measured font height and remain inside the
  DNA-line width. Long groups shorten names while retaining a coordinate suffix
  when space permits; hover and context-menu copy preserve complete names.
- A maximum of six label lanes prevents a dense region from expanding all DNA
  rows without bound. A +N cuts badge opens the complete grouped top-strand list
  for that line. The list supports Copy List, Go to Cut and double-click navigation,
  including in read-only cloning previews. Changed source DNA/topology blocks
  navigation from an already opened list. The list never edits source DNA.
- Labels are drawn over their leader lines to keep names readable. All cut marks
  remain independent of label overflow. Separate top/bottom marks are indexed
  on their actual DNA lines, including staggered cuts that cross a wrap boundary
  or the circular origin, and cuts at a linear molecule's end. Clicking a strand
  marker navigates to that strand's recorded cut; labels use the top-strand cut.
- Underlying enzyme recognition, end chemistry, cut calculations and sequence
  letters are unchanged. Lane height remains uniform across displayed DNA lines;
  the six-lane cap bounds the space reserved by dense enzyme annotations.

- Final verification: 53 focused tests across five modules, 122 packaged checks,
  4 native display checks and 14 broader UI checks passed. Three live desktop
  observations confirmed bounded labels, the complete 69-group list for bases
  1–80, and navigation to position 11 from the selected cut. The generated demo
  was saved with the explicit Show All selection and left open.
- The prior full-suite baseline remains preview.18 (430 tests); the entire suite
  was not repeated for this scoped display/navigation change. Preview.21 is now
  the launcher target. Report: `validation/preview-21-release-summary.json`.

## Preview.22: searchable sequence enzyme review

- Sequence cut lists now filter by enzyme names and displayed cut coordinates.
  Terms are case-insensitive and all entered words must match. The matching count
  is explicit; Previous/Next visits only visible rows. Empty results clear row
  selection and disable selected-cut actions. Ctrl+F focuses the filter.
- Copy Selected includes one cut group. Copy All retains every group from the
  opened list, including filtered-out rows, with explicit copy scope and source
  status. Changed/unavailable source DNA blocks navigation while retaining
  labelled historical copies.
- Keep list open after navigation supports reviewing successive cuts without
  reopening the list. Default navigation still closes the dialog. The review
  remains a modal, read-only snapshot of the displayed enzyme groups on one line.
- Enzyme options now include Review Enzymes on Current Line, and enzyme-label
  context menus expose the line review even when labels fit without overflow.
  Empty lists provide guidance; original catalogue/set controls remain available.
- No enzyme-recognition, cut-coordinate, chemistry or biological models changed.

- Final verification: 43 focused tests across four modules, 124 packaged checks,
  4 native display checks and 14 broader UI checks passed. Three live desktop
  observations confirmed 69 cut groups, BmeDI filtering to 35 matching groups,
  and Next/Go to Cut navigation to position 4 while the list remained open.
  The verified generated demo remains open; no research files were opened.
- The prior full-suite baseline remains preview.18 (430 tests); the entire suite
  was not repeated for this scoped UI change. Preview.22 is now the launcher
  target. Report: `validation/preview-22-release-summary.json`.

## Preview.23: whole-DNA enzyme review

- Enzymes → Review Enzymes in Entire DNA opens all top-strand cut groups for
  the selected enzyme set across the current DNA. The same command appears
  in sequence enzyme options. It includes omitted sequence labels, supports
  name/coordinate filters, Previous/Next, selected/all copying and keep-open
  navigation. It does not add enzymes that are not selected for display.
- Whole-DNA tables use a model that loads visible rows rather than creating a
  widget item for every cut. Snapshots are bounded to 200,000 distinct ordered
  cut groups and 20 million text characters. Oversized reviews request a smaller
  enzyme set. Source changes still block navigation and label historical copies.
- Filtered rows preserve original cut coordinates, including far-away sites and
  linear endpoints. Choosing a cut from a Map-originated review now opens
  Sequence view at that position. Current-line reviews retain their existing
  behavior and remain available for smaller local lists.
- Fixed an enzyme-name search refresh callback that was attached to the line
  review opener rather than the site-update method. Search results now refresh
  immediately when displayed restriction sites change.
- These are navigation, rendering and search-refresh changes. No restriction
  recognition, cut calculations, end chemistry or biological reaction models changed.

- Final verification: 50 focused tests across five modules, 126 packaged checks,
  4 native display checks and 14 broader UI checks passed. The 20,000-group
  native fixture opened in 0.543 seconds on this machine; this is not a universal speed claim.
- Preview.23 was opened with the verified generated demo. One live desktop
  observation confirmed the new application was running. Further manual
  navigation was deferred after user input was detected in the demo window;
  native, model/menu integration and packaged navigation checks passed.
- The prior full-suite baseline remains preview.18 (430 tests); the entire suite
  was not repeated for this scoped update. Preview.23 is the launcher target.
  Report: `validation/preview-23-release-summary.json`.


### Preview.24: source-identified enzyme cut exports

- Current-line and entire-DNA reviews export TSV with explicit All, Matching or
  Selected scopes. Copy commands retain their existing scopes.
- Reviews capture source name, length, topology, reference SHA-256 and UTC time.
  Exports retain that snapshot after edits and report whether the source still
  matches. Coordinates distinguish zero-based boundaries from before-base labels,
  including a linear endpoint after the final base.
- Spreadsheet formulas in text are escaped. Files stream through an atomic
  replacement; failed writes preserve existing output. These lists report selected
  enzyme groups, not additional cut calculations or reaction predictions.

- Final preview.24 verification: 32 focused tests across four modules, 128 packaged checks, four native display checks and 14 broader UI checks passed. Both themes were visually reviewed. The launcher now targets preview.24. No new manual desktop navigation was performed; the prior full-suite baseline remains preview.18 (430 tests). Report: `validation/preview-24-release-summary.json`.


### Preview.25: accurate primer-track selection

- Hybridization display clicks select the actual displayed binding site, including
  alternate and reverse-strand sites, while double-click editing targets the
  original primer record. Primers without a saved primary site can still have a
  displayed hybridization site selected. Duplicate names/oligos retain identity.
- Circular split tracks retain the complete binding interval and transient
  hybridization details. Selecting either half highlights the full origin-crossing
  site. Removed primer records cannot redirect a stale click to a similar primer.
- Sequence clicks link the primer-list row and clear an old feature highlight
  without switching views. Tooltips identify the displayed coordinates/strand;
  5′-only displays explicitly do not establish 3′ binding. Read-only preview menus
  disable primer editing/deletion while retaining copy controls.
- Primer-list refreshes retain the selected record across theme changes and
  reordering; removing it clears the selection instead of choosing a duplicate.
- This is a selection/identity correction. Binding search, thermodynamics and
  reaction models are unchanged; transient display links are not saved metadata.

- Final preview.25 verification: 39 focused tests across three modules, 130 packaged checks, four native display checks and 14 broader UI checks passed. Both themes were visually reviewed; theme-refresh selection loss found during native testing was fixed and rechecked. The launcher now targets preview.25. The prior full-suite baseline remains preview.18 (430 tests); this was a scoped update. Report: `validation/preview-25-release-summary.json`.


### Preview.26: readable primer labels and precise site outlines

- Sequence primer labels stay within the DNA-line width, with names capped at
  280 logical pixels and elided when needed. Full names and binding coordinates
  remain available on hover. All primer arrows remain; there is no omitted-label
  policy or new cap on the number of primer rows in this update.
- Label rows use font-aware spacing. Lane allocation, painting, selection outlines
  and hit testing share the same geometry, including forward/reverse tracks and
  labels shifted left near the end of a line. DNA bases remain separately clickable.
- Selecting a displayed hybridization site outlines that site, rather than all
  sites belonging to the same primer. Both halves of a circular-origin site stay
  outlined together; editing still targets its original primer record.
- Label backgrounds mask enzyme guide lines so they cannot run through primer
  names; arrows and DNA bases remain independently clickable.
- These changes affect display and selection only. Primer binding calculations,
  thermodynamics, sequence data and cloning models are unchanged.

- Final preview.26 verification: 42 focused tests across four modules, 132 packaged checks, four native display checks and 14 broader UI checks passed. Light/dark layouts were visually reviewed, including crowded labels and enzyme guides. An initial validation-module encoding error was corrected before rebuilding and passing the packaged checks. The launcher now targets preview.26. Full-suite baseline remains preview.18 (430 tests); this update used scoped regression. Report: `validation/preview-26-release-summary.json`.


### Preview.27: common features and annotated Gibson vector maps

- Features → Detect Common Features and Gibson Vector → Detect Features open a
  populated independent library and run a local background search automatically.
  Exact matches start checked; Add N Features applies one undoable annotation
  batch. DNA letters are unchanged. Changes to the source or search inputs
  invalidate results and block stale navigation/application.
- The default library has 22 templates after collapsing identical CDS aliases
  and the nested T7 priming motif. Public references cover pUC19 lacZ-alpha and
  origin variants, bla variants, tet, ROP, p15A/f1 origins, EGFP, neo/aph markers,
  lacI, T7/tac control regions, lac operator, GST and published priming motifs.
  It is smaller than SnapGene's proprietary database. Unmatched variants require
  a custom library or separately reviewed similarity search; no feature is guessed.
- Reviewed public sources and hashes are in third_party/common_features/sources.json.
  pUC19 coordinates follow the NEB pUC19 map against INSDC L09137.2. Other additions
  retain versioned INSDC U55762.1, EF442785.1 and U13853.1 feature provenance.
- Cloning previews now use the main map controls: Features, Feature labels,
  Primers and Enzymes display toggles, Automatic/Circular/Linear view, zoom, rotate
  and reset. The new Features list links annotation selection to map/sequence and
  supported cloning-region inputs. Vector enzyme sites follow the document's
  selected set; sites from that DNA are not copied to fragment/product maps.
- Added/removed annotations refresh the Gibson vector map, feature list, sequence
  copy and vector summary. Source annotation changes invalidate an old assembly
  proposal. Product view/display inspection leaves a valid proposal intact.
- The workflow was compared with SnapGene's public Detect Common Features guide:
  https://support.snapgene.com/hc/en-us/articles/10383939889940-Detect-Common-Features
  Source coordinate reference: https://www.neb.com/-/media/nebus/page-images/tools-and-resources/interactive-tools/dna-sequences-and-maps/puc19_map.pdf
- Cloning reaction models and laboratory validation claims are unchanged.

- Final preview.27 verification: 61 focused/library tests across five modules, 137 packaged checks, six native interface checks and 14 broader UI checks passed. Public pUC19 L09137.2 produced seven checked matches that appeared in the Gibson vector map; one Undo removed the batch with unchanged DNA. Light/dark layouts were visually inspected. A hidden-test-window visibility assertion was corrected before the final packaged pass. The launcher now targets preview.27. Full-suite baseline remains preview.18 (430 tests). Report: `validation/preview-27-release-summary.json`.


### Preview.28: inspect proposed annotations before adding

- Detection results have linked read-only Map and Sequence previews of the selected
  proposal alongside copies of existing source annotations. Row selection works
  with mouse or keyboard, including reverse and circular-origin features. Only the
  selected proposal is previewed; other candidates are not presented as annotations.
- The selected summary distinguishes exact versus putative matching, shows current
  inclusion state and says Not yet added. A plain-text notes/source pane retains
  provenance and translation-review warnings. Full long names remain inspectable.
- Proposals with the same complete region segments, feature type and strand as an
  existing annotation start unchecked, even if names differ. Existing labels are
  named in the review; users may explicitly add another label. Existing annotations
  are not renamed, replaced or deleted. Different feature types/strands are distinct.
- Checking boxes or changing columns within a row preserves the displayed snapshot.
  Source/search changes clear the map and sequence preview and block stale addition.
- The default library remains 22 templates. Detection, translation, cloning models
  and laboratory validation claims are unchanged.

- Final preview.28 verification: 70 focused tests across six modules, 139 packaged checks, five native interface checks and 14 broader UI checks passed. Both themes, circular/reverse proposals, snapshot isolation, same-region defaults and stale-source clearing were checked. The launcher now targets preview.28. Full-suite baseline remains preview.18 (430 tests). Report: `validation/preview-28-release-summary.json`.


### Preview.29: searchable feature review with explicit addition scope

- Detected-feature results support case-insensitive all-word filtering across
  names, types, displayed coordinates, notes, existing labels and forward/reverse
  direction words. Ctrl+F focuses this filter; Enter/Shift+Enter and Previous/Next
  navigate only visible proposals using their original source coordinates.
- A selected match remains in place if it still matches. Changing its checkbox or
  applying a matching filter preserves the current preview snapshot. Empty results
  clear Map/Sequence previews and disable match navigation.
- Filtering does not change inclusion decisions. The review displays total checked
  proposals and how many are hidden by the filter. Add N Features always adds all
  checked proposals, including hidden rows; its tooltip states this scope.
- Linked Map/Sequence feature selections now return a consistent range format
  after a preview is cleared and restored, including filtered review navigation.
- Source/search changes clear results, counts and previews. Hidden rows cannot be
  used for document navigation. Feature matching, the 22-template default library,
  DNA, translation and cloning models are unchanged.

- Final preview.29 verification completed 22 November 2026: 80 focused tests across seven modules, 141 packaged checks on the isolated final rerun, eight native interface checks and 14 broader UI checks passed. Both themes, filtered navigation, hidden checked counts, source invalidation and restored sequence selections were checked. An earlier alignment clipboard assertion did not recur on the isolated rerun; its cause was not established. The launcher now targets preview.29. Full-suite baseline remains preview.18 (430 tests). Report: `validation/preview-29-release-summary.json`.


### Preview.30: useful annotation details in read-only previews

- Double-clicking a feature in cloning/review Map, Sequence or Features views opens
  a read-only details snapshot. Sequence context menus provide View Feature Details;
  feature edit/delete commands are disabled when no editing engine is attached.
  Document editors retain their existing feature edit actions.
- Primer activation in a preview opens its ordered 5′→3′ oligo, description, saved
  primary interval and the selected displayed site. Alternate, reverse and circular
  sites are reported separately from the saved primary annotation. Read-only primer
  menus provide a details command while edit/delete commands remain disabled.
- Details retain immutable text and copy controls, not source/editing objects.
  Feature reference DNA concatenates top-strand segments in their listed order;
  the UI states that it is not reverse-complemented coding DNA or a translation.
  Removed records and out-of-range simple coordinates cannot open a stale inspector.
- A viewer without an editing engine cannot enter DNA edit mode, including through
  direct toggle calls. Normal document editing remains available. Biological
  matching, cloning models and the 22-template common-feature library are unchanged.

- Final preview.30 verification: 85 focused tests across eight modules, a final 12-test inspector subset recheck, 144 packaged checks, four native interface checks and 14 broader UI checks passed. Both themes, reference segment ordering, alternate primer sites, immutable snapshots, source editor behavior and read-only edit-mode guards were checked. The launcher now targets preview.30. Full-suite baseline remains preview.18 (430 tests). Report: `validation/preview-30-release-summary.json`.


### Preview.31: fresh feature-match evidence and retained provenance

- Every detection result records the scores/method and template name/type/length
  for that search. Reserved gge_match_* values inherited from a custom template
  are replaced; malformed or old scores cannot mislabel an exact hit as partial.
  The source library and its metadata are not modified by searching.
- Match inference is recorded separately from the template's source inference.
  Exact result notes distinguish the new report from quoted library notes.
  Result filtering searches those library notes, avoiding generated boilerplate.
- Partial/similar results retain citations, source accession/region, cross-references
  and library notes. They stay misc_feature and start unchecked. Full-template
  translation, codon and programmed-exception instructions are not copied to these
  putative annotations; exact exception-bearing CDS matches still require review.
- The review pane shows readable method/template/source labels. Alignment scoring,
  placement, identity/coverage thresholds, match limits, cloning models and the
  22-template default library are unchanged. This is computational evidence at
  detection time, not ongoing validation after editing or experimental validation.

Preview.31 validation (22 November 2026): 87 focused tests across eight modules, 146 packaged checks, four native UI checks and 14 general UI checks passed. Native light/dark screenshots were inspected using the Windows renderer. The usual launcher now selects preview.31. See validation/preview-31-release-summary.json for scope, executable hash and limitations; the prior full-suite baseline remains preview.18 (430 tests).

### Preview.32: expandable proposal review and complete annotation details

- Detected-feature review now keeps its wrapped proposal summary visible as the
  horizontal splitter changes width. A vertical splitter lets the user expand
  annotation notes instead of limiting them to a 90-pixel pane.
- Details opens a separate read-only snapshot with the selected proposal's full
  name, match/source information, qualifiers and reference DNA. Copy controls
  are available in that window; opening it does not add annotations or an Undo
  step. Reverse hits show top-strand reference DNA, and circular-origin hits
  concatenate their listed segments. The window explains that convention.
- Empty filters and source changes disable proposal details. An unannounced DNA
  change is checked again before opening the window. Existing matching algorithms,
  the 22-template library, cloning models and saved evidence remain unchanged.

Preview.32 validation (23 November 2026): 91 focused tests across eight modules, 147 packaged checks, six native UI checks and 14 general UI checks passed. Native light/dark screenshots and the full Details window were inspected. The usual launcher now selects preview.32. See validation/preview-32-release-summary.json for scope, executable hash and limitations; the prior full-suite baseline remains preview.18 (430 tests).

### Preview.33: filtered bulk proposal choices

- Check Exact Matches checks visible proposals with full identity and coverage
  whose region/type/strand do not duplicate an existing annotation.
  Partial/similar proposals and existing aliases retain their prior choices.
- Uncheck Visible clears only visible proposals, including manually checked
  partial hits. Hidden choices stay unchanged and remain explicitly counted.
  Add Features still adds all checked proposals, including hidden ones, as one
  Undo step. These controls do not add annotations themselves or rebuild previews.
- Empty visible result sets disable both controls. DNA changes invalidate the
  review; bulk operations also verify the detection source before changing choices.
  Feature libraries, matching algorithms and cloning models are unchanged.

Preview.33 validation (23 November 2026): 95 focused tests across eight modules, 148 packaged checks, eight native UI checks and 14 general UI checks passed. Native light/dark layouts were inspected. The usual launcher now selects preview.33. See validation/preview-33-release-summary.json for scope, executable hash and limitations; the prior full-suite baseline remains preview.18 (430 tests).

### Preview.34: faster primer lists and cloning primer inspection

- My Primers now filters names and ordered sequences, reports matching/total
  counts and sorts columns in either direction using numeric lengths, Tm, GC and
  primary-site coordinates. Sorting changes only display order; edits and
  visibility changes target original primer identities. A selected sequence-track
  primer clears a conflicting filter so its record can be revealed.
- Ordinary row clicks show a bounded, escaped summary without calculating
  secondary structures. Use Analyze for those calculations. Ambiguous oligos
  show unavailable Tm/GC instead of displaying 0 as a measured property.
- Details opens the ordered oligo and saved primary-site DNA in a read-only
  snapshot. Descriptions and names remain literal text. Full content remains
  available in Details even when the compact summary is shortened.
- All shared cloning previews now include a sortable, searchable Primers tab.
  Single-click selects the saved primary binding interval, including circular
  origin splits; double-click opens a read-only inspector. Sorting retains source
  record identity. Changed sources require a fresh selection. Filtering a preview
  is inspection only and does not invalidate the assembly product.
- These controls follow familiar primer browsing conventions documented at
  https://support.snapgene.com/hc/en-us/articles/34537865504148-Changes-to-Primers-View-in-SnapGene-8-0
  They do not claim identical UI behavior or complete SnapGene equivalence.
  No primer matching, thermodynamics or cloning reaction algorithms changed.

Preview.34 validation (23 November 2026): 73 focused tests across seven modules, 150 packaged checks (including RNA folding worker), five native UI checks and 14 general UI checks passed. The assembly matrix passed 108 homology plans, 32 Golden Gate plans, 420 independent PCR reconstructions and eight invalid-input guards. The broad source run executed 552 tests with zero assertion failures and three source-wheel RNA initialization errors; it is not a clean full-suite pass. The previous clean full-suite baseline remains preview.18 (430 tests). Details and executable hash: validation/preview-34-release-summary.json.

### Preview.35: draft overlap choices and designed-primer review

- Gibson, In-Fusion and HiFi expose Choose Overlapping PCR Primers. This dialog
  edits a draft, including named per-junction overlap rows, preparation/allocation,
  target annealing Tm and length limits. Cancel keeps the ready product. Choose
  Primers applies the settings and recalculates. Legacy mode disables settings
  that it does not use. Changed sources require choosing again.
- Homology and Golden Gate primer tables distinguish added 5′ tail and template
  binding segments. Primer Details opens a read-only snapshot with exact copy
  controls, separate annealing/full-oligo Tm estimates, and linked Map/Sequence
  inspection of the selected/oriented template. Full-oligo Tm is in Details rather
  than crowding the compact table. Template numbering is explicitly local to the
  prepared/oriented DNA, rather than original source-file numbering.
- Adding designed primers is atomic and undoable as one batch; source plan
  records are not modified. The confirmation count stays correct. Primer-only
  annotation edits preserve the ready assembly and chosen primer names. The
  workflow verifies all other source fields before accepting that update, so DNA,
  features or chemistry changes still invalidate old products and primer details.
- Renaming a designed homology primer retains boundary and chemistry-review notes.
  Blank names revert to the existing name. Primer-list reference selection clears
  previous feature highlights. Compact primer summary copying no longer contains
  visual zero-width wrapping characters.
- The independent assembly algorithms, reaction-model limits and 22-template
  common-feature library are unchanged. No experimental validation is claimed.
  The installed SnapGene Viewer 8.2.2 primer list and cloning-menu placement were
  inspected; licensed cloning dialogs were unavailable, so official public guides
  supplement that comparison. The resulting UI is independently implemented.

Preview.35 validation (23 November 2026): 104 focused tests across 11 modules, 153 packaged checks, five native UI checks and 14 general UI checks passed. Three RNA core tests passed with source RNA loaded before Qt. The earlier broad source run is not a clean pass; its remaining full RNA UI recheck is recorded. The usual launcher selects preview.35. Details and executable hash: validation/preview-35-release-summary.json.

### Preview.36: on-demand cloning workspaces and coherent source previews

- My Primers now uses compact, animated disclosure rows. Expand/Collapse All
  reveals the complete ordered oligo, explicit full-oligo Tm/GC and descriptions.
  Optional columns and an exact Copy Primer action support different viewing needs.
- Action-selection checkboxes are separate from map-visibility checkboxes. Hidden
  checked records are counted, sorting preserves source-order PCR choices, and
  Show/Hide actions are undoable. Equal primer records are edited/deleted by identity.

- DNA documents create the cloning panel only when requested. The panel creates
  each method on first use and keeps its draft state for later visits. Dedicated
  menu windows construct the requested family and restore it to its original
  place on closing; enzyme sites and current source information apply to newly
  created methods. Source-event subscriptions are removed with the panel.
- In generated construction checks on this computer, document widgets fell from
  3,694 to 637. Median construction time was about 9.50 s before and 0.65 s after.
  These measurements exclude background analysis and painting and vary with load;
  they are not a universal startup-time promise.
- Source selectors refresh their DNA document lists when opened, keep the selected
  source when available, show lengths, and do not clear a ready product merely by
  opening the list. Choosing a source copies its current DNA and annotations; it
  must be chosen again to reload later source edits.
- File/open-document imports now refresh donor feature and primer previews after
  annotation metadata is attached, including the selected multi-insert entry.
  The imported original remains unchanged.
- Read-only Sequence previews refresh custom/history DNA colours and primer
  hybridization settings separately from reaction data. View-only source changes
  preserve a valid molecular plan. Replaced-but-identical source records refresh
  table identities, keeping annotation inspection attached to current records.
- No cloning, hybridization or translation algorithms changed. The default
  independent common-feature library remains 22 templates.

Preview.36 final validation (23 November 2026): 599 source tests, 158 isolated packaged checks, five native cloning checks, six native primer checks and 14 general UI checks passed. Source RNA was preloaded before Qt. A native tree-item lifetime issue found during broad testing was fixed with deferred refresh, followed by a clean full rerun. Final construction measurements are 636 widgets per generated DNA document and a 0.85 s local median, versus 3,694 widgets and 9.50 s in preview.35; construction only, with variable machine load. The usual launcher selects preview.36. Hash, evidence and remaining limits: validation/preview-36-release-summary.json. No sharing ZIP was generated.

### Preview.37: annotated Golden Gate fragments and products

- Imported Golden Gate files now retain independent snapshots of features,
  primers, topology and display data in Map/Sequence/Features/Primers previews.
  Renaming or moving a row keeps its records together. DNA edits detach stale
  imported annotations rather than assigning them to changed bases.
- Reverse complement remaps feature segments, primer strands/binding intervals
  and declared end chemistry, while preserving ordered oligos and original files.
  Unsupported positional qualifiers block a flip before any row is changed.
- Successful prepared-fragment and PCR-design products retain intact source
  features and bound primers using verified DNA and simulator input-row identities.
  Matching names or repeated DNA do not substitute for a coordinate mapping.
  Linear reordering, added/reused fusion bases, and circular closure are covered.
- Annotations interrupted by a cut or duplicating a collapsed closing overhang
  are omitted with counts. Partial-feature reconstruction is not inferred.
  Positional translation exceptions are flagged for review before translation.
- Designed-primer columns now label annealing Tm compactly and retain full
  names/values in tooltips. Assembly sequences and ligation fidelity rules are unchanged.

Golden Gate source inspection now also preserves selected bases and scroll context when editing fusion ends, navigating columns in the same row, or editing another row. Generated annotation simulations passed 288 cases across four Type IIS enzymes, linear/circular products, prepared/PCR inputs, added/reused fusion bases and 1/2/4 fragments. They verified 2,016 feature coding-DNA mappings and 1,344 retained primer records; these are computational checks, not experimental validation.

Shared cloning file imports (including Gibson insert inputs and Golden Gate files) now read the application primer sidecar when present. Matching embedded records are merged by name, oligo, binding interval and strand, preserving the larger duplicate-record count rather than discarding repeated primers or doubling embedded copies. GenBank primer records still require the accompanying sidecar; native GGE and DNA workflows also retain embedded records.

Preview.37 final validation (23 November 2026): 616 source tests with no failures/errors/skips, 162 isolated packaged checks, four native Golden Gate UI checks, 14 general UI checks, and three save/reopen format checks passed. The 288-case annotation simulation preserved 2,016 feature DNA mappings and 1,344 primer records. Source RNA was preloaded before Qt. The usual launcher now selects preview.37. Artifact hash, evidence and remaining limits: validation/preview-37-release-summary.json. No sharing ZIP was generated.

### Preview.38: intact homology annotations and primer persistence

- Gibson, In-Fusion and NEBuilder HiFi products now retain intact bound vector
  primers and fully selected donor primers, including duplicate records and 5-prime
  tails. Primer sequences stay in their original ordered orientation; binding
  intervals and strands follow trimming, reversal and product placement.
- Reversed joined donor features retain their coding-segment order. Vector
  features and primers disrupted by an insertion/replacement are omitted with
  explanations, including original circular-origin sites cut by the new junction.
  Existing joined regions and intact origin sites retain their mapped segments.
- Annotation mappings verify source DNA against the intended product before
  copying records. Retained counts, omission explanations and review notes remain
  in the plan report after PCR-primer renaming.
- Unchanged programmed translation exceptions remain valid. Moved/reversed
  positional qualifiers are flagged before translation; their internal coordinates
  are not silently reused as though they belonged to the product. Implicit reverse
  origin features require coding-order review. Explicit overlapping joined parts
  can be retained where the same original bases remain unambiguous.
- Reopening documents now uses the same duplicate-aware embedded/sidecar merge as
  cloning imports. It preserves repeated primer records and parsed native construct
  history. GenBank primer data still requires its matching sidecar.
- Generated homology validation passed 432 assembly cases, 2,520 donor feature
  mappings, 3,528 donor primer records and 2,016 protein comparisons. The existing
  288-case Golden Gate annotation matrix also passed with the shared mapper.
  These checks establish computational sequence consistency, not experimental yield.

Unbound primer placeholders are matched without treating an unspecified site/strand as a separate physical record. This prevents DNA-file reopening from inventing an additional reverse primer, while preserving intentional duplicate record multiplicity. Native saved provenance is retained during the sidecar merge.

Homology previews now also track copied primer-record content. Editing or removing baseline source records requires a fresh preview. Pure additions keep the DNA plan ready with a visible reminder to preview again to include new annotations; Undo clears that reminder when the source records match again. Visibility, colour and Tm-cache changes do not invalidate the DNA plan.

Preview.38 final validation (23 November 2026): 634 source tests with no failures/errors/skips, 166 isolated packaged checks, four native homology UI checks, 14 general UI checks and three save/reopen format checks passed. The homology annotation matrix passed 432 cases, preserving 2,520 donor feature mappings, 3,528 donor primer records and 2,016 protein comparisons. The 288-case Golden Gate matrix also passed. Source RNA was preloaded before Qt. Primer snapshot freshness, duplicate/unbound record reopening and native history are covered. The usual launcher now selects preview.38. Hash, evidence and remaining limits: validation/preview-38-release-summary.json. No sharing ZIP was generated.


## Preview.39 — compact sequence annotation layout

Sequence blocks now reserve primer, coding, feature, enzyme and ORF rows only where
they occur. Explicit selected reading frames still occupy their selected rows.
Scrolling uses pixel offsets and supports annotation blocks taller than the viewport.
DNA and annotation clicks, selection overlays, read alignment linking and the minimap
use the same local geometry. Display options preserve the biological scroll anchor.
Fractional display scaling no longer invalidates every cached line on repaint, and
amino-acid numbering no longer overprints multiple labels in the same row.

This is an independent preview; annotation density can still require substantial
space on the affected line. It does not add reaction chemistry or experimental yield
validation. Source-data and compatibility limitations above continue to apply.


Preview.39 final validation (23 November 2026): 641 source tests passed with no failures, errors or skips; 170 packaged checks, eight native UI checks and 14 general UI checks passed. A 96-case frame/ORF layout matrix rendered 588 ORF blocks and 36,896 residue cells within their local row bounds. The dense generated fixture used 1,616 pixels versus 5,712 under the former uniform-row model (71.7% less); this is fixture-specific. The 200 kb general UI check measured 0.12 seconds for navigation/scroll/paint and 0.18 seconds for edit/refresh. Source RNA was preloaded before Qt; clipboard-using source and packaged checks were sequential. The usual launcher selects preview.39. Evidence, hash and limitations: validation/preview-39-release-summary.json. No sharing ZIP was generated.


## Preview.40 — circular-origin donor selection

An unchanged imported/open circular donor can be selected across its origin by
setting start after end (for example, 351 to 60). Both spans are highlighted in
Map/Sequence. A connected origin-spanning feature can set this region; unrelated
joined regions still require an explicit contiguous selection. One-based equal
start/end selects one base; start immediately after end selects a full revolution.
Use selection now keeps a copied source model and its annotations rather than
pasting letters alone. DNA edits detach imported annotations and circular status.

Gibson, In-Fusion and HiFi crop/orient prepared circular donor arcs while retaining
intact features, coding-segment order and primary primer records. Annotations cut by
the selected boundaries are omitted with the existing review notes. Reordering
donors restores each source snapshot and region. Linear/pasted DNA cannot silently
wrap; reload a circular source to use that operation. Vector replacement coordinates
remain non-wrapping. Other cloning methods share the DNA input helper; this update's
annotation-transfer validation specifically covers the three homology families.

Computational assembly checks verify DNA and coordinates, not experimental yield.
Complete SnapGene equivalence and unrestricted file interoperability remain unclaimed.


Preview.40 final validation (23 November 2026): 649 source tests passed with no failures, errors or skips; 173 packaged checks, five native circular-donor UI checks and 14 general UI checks passed. The 144-plan circular-donor matrix retained 324 feature mappings and 396 primer mappings with 288 coding-protein comparisons, across three methods, both orientations, four origin arcs, three generated donor DNAs and opened/PCR vectors. These are computational sequence checks, not reaction-yield validation. The local 200 kb general UI check measured 0.14 seconds for navigation/scroll/paint and 0.17 seconds for edit/refresh. Source RNA was preloaded before Qt; source and packaged clipboard checks ran sequentially. The usual launcher selects preview.40. Evidence, hash and remaining limits: validation/preview-40-release-summary.json. No sharing ZIP was generated.


## Preview.41 — primer focus and lazy preview selection

Primer navigation and primer-name Find now reveal the active label, arrow and
binding DNA together when their displayed extent fits. For sites spanning a large
circular gap or a block taller/wider than the viewport, focus favours the recorded
site start and its label. Fixed-width views also adjust horizontal scrolling.
Existing display choices and biological selections are retained; hidden primer
tracks are not forced on. A deferred focus pass follows layout/rewrap, and a new
DNA selection, wheel event or scrollbar drag cancels pending focus. Mouse selection
with scrolling disabled keeps its existing scroll position.

Cloning primer lists remember the selected source record until Sequence is created,
and restore focus on tab return. Record identity distinguishes duplicate names and
identical oligos. A source change or manual DNA/map selection clears that pending
list choice. Circular list selection retains its ordered source-arc text. Ordinary
manual secondary-site selections retain their active site when returning to an
unchanged preview. This is navigation state, not a new stored binding-site claim.

Very crowded labels and full circular selections cannot always fit in one viewport;
the affected start label takes priority. No new reaction-success or complete
SnapGene-parity claims are made by this interface update.

Preview.41 navigation handoff: selecting an assembly junction or changing a fragment-region highlight cancels the previous primer-list choice and removes its active outline. Focus tests wait for observable settled geometry rather than a fixed paint delay.


Preview.41 final validation (23 November 2026): the final frozen-source revision passed 663 tests with no failures, errors or skips. The corresponding executable passed 177 isolated packaged checks, nine native UI scenarios and 14 general UI checks. Cases cover two-line site focus, hidden tracks, dense reverse lanes, origin sites, wide fixed lines, exact duplicate record identity, first lazy Sequence creation, tab return, Find, cancelled deferred focus, junction/region handoff and same-bases feature handoff. Native focus checks wait for observable settled geometry. The 200 kb local UI fixture measured 0.10 seconds for navigation/scroll/paint and 0.18 seconds for edit/refresh. RNA was loaded before Qt in source checks; source and packaged clipboard checks ran sequentially. Earlier preview.41 reports are superseded by validation/preview-41-release-source.json and validation/preview-41-packaged-release.json. The usual launcher selects preview.41. Evidence, hash and limitations: validation/preview-41-release-summary.json. Translation-remapping prototypes remain unshipped; the requested five-hour work goal remains active. No sharing ZIP was generated.


## Preview.42 — verified cloning translation-coordinate transfer

Cloning annotation transfer now remaps exact local three-base `transl_except`
locations through retained-DNA intervals, including reverse/cropped donors, joined
exons, explicit overlapping slippage segments and circular-origin codons. Acceptance
requires unchanged full coding DNA (including incomplete ends), coding-base order,
complete codon positions and computed amino-acid records. No existing review marker
is cleared automatically. Scalars/lists and amino-acid names remain in their source
form; new positions are serialized and parsed again to verify their order.

A bounded `gge_coding_remap` qualifier records the transfer in readable text (at most
eight records of 5,000 characters). This is application metadata, not an INSDC
standard qualifier; other software may ignore it. GenBank, DNA and native GGE
reopening are checked in this app, without claiming third-party interoperability.
Unstructured notes are retained verbatim and may refer to historical coordinates.

Imported exceptions reject oversized endpoints and non-three-base locations before
base-position expansion. Exact local coordinates and a coding strand are required.
Remote/fuzzy locations, partial one/two-base TERM exceptions, other positional
qualifiers (`anticodon`, `rpt_unit_range`, `tag_peptide`), ambiguous mappings and
unsupported feature shapes remain for review. The original expression and a reason
are retained; the DNA plan can remain usable while that feature cannot translate.
Automatic transfer is bounded to 250,000 coding bases per feature. These limits do
not claim complete INSDC support.

The shared retained-annotation mapper serves the homology workflows and supported
Golden Gate products. Whole-molecule orientation and Golden Gate source flipping
still reject positional annotations pending their separate integration. This update
does not infer biological exceptions, reaction yield or experimental success.

Reference syntax: https://www.insdc.org/submitting-standards/feature-table/


Preview.42 final validation (23 November 2026): 679 source tests passed with no failures, errors or skips; 181 isolated packaged checks, six native UI scenarios and 14 general UI checks passed. The 384-plan generated translation matrix verified 384 protein records and 2,496 codons across simple, circular-origin, joined-exon and overlapping-slippage features, both strands/orientations, three homology methods, two vector preparations and insertion/replacement. Native checks include individually selectable reverse-strand Sec codons and read-only transfer details. GGE, DNA and GenBank reopening retain the supported exception and provenance within this app. The local 200 kb UI fixture measured 0.11 seconds for navigation/scroll/paint and 0.13 seconds for edit/refresh. RNA was preloaded before Qt in source tests; source and packaged clipboard checks ran sequentially. The usual launcher selects preview.42. Evidence, hash and remaining limits: validation/preview-42-release-summary.json. No sharing ZIP was generated. The requested five-hour work goal remains active.


## Preview.43 — programmed translation through orientation and source flips

Whole-DNA reverse complement and circular-origin changes now reuse the verified
exception-coordinate transfer from preview.42. Exact local complete exceptions and
explicit joined/slippage coding paths retain their full coding DNA and computed
protein. Repeated positions inside an explicitly declared codon are serialized in
order without deduplicating them. Layout whitespace in wrapped INSDC exception
expressions is ignored after the existing raw-input size checks.

Golden Gate source flipping uses the same operation, retains ordered primer oligos,
swaps the declared fusion ends and can feed a successful product with the same
programmed protein. The orientation preview reports verified feature counts and
remaining translation-review markers. Apply checks an independent deep document
snapshot, so in-place qualifier changes during review cannot bypass the stale-data
guard. A zero-origin no-op keeps metadata and creates no Undo step.

Unsupported absolute fields (anticodon, repeat ranges, tag-peptide coordinates),
invalid/missing/remote/fuzzy exceptions, existing exception-review flags and implicit
reverse-origin ambiguity still reject real orientation operations without source
mutation. Non-positional slippage annotations retain existing review markers; where
only a boolean slippage annotation cannot be protein-verified, its mapped parts can
remain with an explicit review reason. Unstructured notes remain verbatim.

The 250,000-coding-base verification bound and preview compatibility limits remain.
Native/DNA/GenBank reopening is tested within this app; provenance text can normalize
its layout. Two actual orientation operations add audit records, while Undo restores
the exact earlier document. Computational consistency does not establish biology or
reaction yield. Rare repeated full codons sharing a display centre remain a sequence
UI priority; the underlying computed protein records retain those residues.


Preview.43 final validation (24 November 2026): 694 source tests, 185 isolated packaged checks, six native UI scenarios and 14 general UI checks passed. The 1,944-transform generated matrix checked 1,944 computed proteins and 3,888 primer sites across both strands, all 80 origins and reversal, including joined and repeated coding positions. Declared chemistry swaps and color intervals were checked as metadata, not experimental chemistry. GGE/DNA/GenBank reopening, exact Undo/redo, stale in-place annotation edits and disabled invalid previews are covered. The local 200 kb UI fixture measured 0.18 seconds for navigation/scroll/paint and 0.31 seconds for edit/refresh. Source RNA preceded Qt; source and packaged clipboard checks were sequential. The usual launcher selects preview.43. Evidence, hash and remaining limits: validation/preview-43-release-summary.json. No sharing ZIP was generated. The five-hour active-work goal remains in progress; idle gaps are excluded.


## Preview.44 — complete and independently selectable translation cells

The sequence view now uses complete coding-order residue records, preserving
explicit full-codon repeats that share a reference centre. Coincident residues
appear in separate local rows, with their original residue indices and numbering.
Independent clicks, Shift-selection, keyboard movement, protein Find and full
translation selection retain all residues on both strands. Coding-DNA copy retains
explicit repeats while the nucleotide highlight identifies reference positions.

Additional coding rows are reserved only on affected DNA lines. Existing frame
choices, one/three-letter display and feature visibility are retained. Overlapping
codon hit areas choose the nearest amino-acid glyph. Height-only resizes, including
scrollbar layout changes, preserve the current pixel position when DNA wrapping
does not change. This resolves the repeated-centre display limitation recorded in
preview.43 without changing the underlying biological sequence.

A complete-record helper backs the sequence viewer. The legacy one-cell-per-centre
API remains available for existing callers and is explicitly not the viewer's
residue source. Native/source/package checks cover the user-facing geometry and
selection, including overlapping feature tracks and all-six-frame display.

Existing preview boundaries and file/biology limits still apply. These are display
and reference-consistency checks, not experimental validation or reaction-yield
predictions. Timing results refer to local generated fixtures only.


Preview.44 dense-block rendering: annotation blocks taller than 4,096 logical pixels paint directly into the visible viewport, with indexed visible-row translation geometry. Normal blocks retain cached images. All residues remain available for scrolling, individual selection, whole-protein selection and coding-DNA copy; no annotations are truncated. A generated 2,505-residue repeated-codon path verifies late-row hits and complete copy without allocating a full-height cached image. This is display consistency, not experimental biology.


Preview.44 final validation (24 November 2026): 706 source tests, 189 isolated packaged checks (terminal exit 0), six native UI scenarios, 14 general UI checks and 180 display combinations / 1,440 rendered residues passed. A generated 2,505-residue dense block retains late-row clicks and whole coding copy without a tall cached image. The annotated 200 kb fixture retained 66,666 records and loaded/scrolled/painted in 0.389 seconds locally. Source RNA preceded Qt; packaged checks ran after source UI checks. The usual launcher selects preview.44. Evidence and hash: validation/preview-44-release-summary.json. No sharing ZIP was generated; five-hour active work remains in progress.


## Preview.45 — primer binding-site browsing

Primer Details now offers a binding-site count and previous/next controls (also
Alt+Left/Right), opening on the clicked secondary site when available. Cloning source
and product inspectors and the Primers table use the same read-only evidence. The
Sequence primer editor also offers Review Saved Primer Binding Sites; changing its
oligo disables that saved-site review until the original oligo is restored. Closed
primer editors release their review snapshots.

The browser captures independent text/coordinate evidence under the document’s
current explicit hybridization settings. It separates saved primary coordinates
from calculated 3′-anchored sites and 5′-only display matches. Aligned fixed-width
oligo/reference text shows unmatched ends, ordered-oligo mismatch positions and
available annealed-segment Tm with the current model’s default conditions. Copy
Reference DNA follows the displayed site, while Copy Primer retains the exact
ordered oligo. The source annotations and hybridization settings are unchanged.

With hybridization off, only recorded evidence is shown. A clicked/primary site
outside current criteria remains labelled recorded-only. Ambiguous primers and
search limits retain available recorded evidence with a reason. Unbound primers
without qualifying sites show no invented region. Origin-spanning reference text
and reverse-oriented comparisons are retained. An unmatched prefix is not assumed
to be a designed cloning tail, and a 5′-only match does not establish extension.

These are immutable review snapshots: later source edits do not refresh them. Close
and reopen for current evidence. Browsing changes this dialog’s text, not the
external map selection or saved primary site. The existing bounded hybridization
model is reused; this release does not claim SnapGene’s full thermodynamics,
primer-template duplex structures, reaction yield or experimental specificity.


Preview.45 final validation (24 November 2026): 722 source tests, 193 isolated packaged checks (terminal exit 0), five native UI scenarios, 14 general UI checks and 640 generated primer scenarios / 1,920 site comparisons passed. Native clipboard copying passed with desktop access; the restricted source process could not round-trip the Windows clipboard. Source RNA preceded Qt, and packaged checks followed all source UI checks. The local 200 kb general UI fixture measured 0.17 seconds for navigation/scroll/paint and 0.19 seconds for edit/refresh. The usual launcher selects preview.45. Evidence and hash: validation/preview-45-release-summary.json. A pre-existing detected reverse-origin coding-order defect is reproduced and is the next integration priority before adding the four curated templates; no existing annotations are silently changed. No sharing ZIP was generated; five-hour active work remains in progress.


## Preview.46 — detected coding order and curated common features

Exact and local-alignment feature detection now stores reverse-strand circular-origin
parts in coding order. New detected annotations retain the correct coding DNA and
protein through intact donor cropping/reversal and supported Gibson, In-Fusion and
NEBuilder HiFi product transfer. This resolves the detector defect recorded during
preview.45. Existing document annotations are not silently reordered.

The independent default library expands from 22 to 26 templates (23 published
entries plus independent priming motifs, with duplicate suppression). Additions are
6xHis, the pET and GST thrombin-site DNA variants and sacB. Exact public annotation
boundaries and source-byte checksums are checked reproducibly against bundled
EF442785.1 and U13853.1 records. Tags carry their computed annotated-frame peptide;
sacB is checked against its source CDS translation. Coordinates, accessions and
source hashes accompany the additions. Exact identity does not establish expression,
cleavage efficiency, activity or selection performance. Partial/similar matches
remain putative and do not inherit an unsupported protein translation.

Save/reopen testing also found that hard paragraph breaks in generated feature notes
could make a GenBank export unreadable. Qualifier layout is now normalized during
INSDC serialization only; source/native notes are unchanged. Imported well-formed
source SHA-256 identifiers reconstruct line-wrapping whitespace. Malformed identifiers
and arbitrary free-text notes are not rewritten by this identifier repair. GGE,
DNA and GenBank retain the tested coding order and source identifier; EMBL output
also reopens with readable notes. GenBank/EMBL note paragraph layout normalizes,
and custom application metadata can still exceed standard qualifier-key lengths.
Third-party reader acceptance and strict INSDC compliance are not established.

The actual detector matrix checks every coding position, coding DNA and protein
for four templates, both strands and all origins of short-tag fixtures, with 14
representative sacB origins. Intact donor crops are validated separately through
all three homology planners. A feature interrupted by a real cloning/linearization
boundary remains omitted with its existing explanation; unsupported partial feature
reconstruction is not inferred. These are computational consistency checks, not
experimental or reaction-yield validation.


Preview.46 final validation (24 November 2026): 731 source tests, 198 isolated packaged checks (recorded terminal exit 0), six native UI scenarios and 14 general UI checks passed. The actual-detector matrix checked 376 detections, 46,080 coding-base positions, 376 proteins and 752 circular annotation transfers. Intact donor crops/reversals and all three homology planners, GGE/DNA/GenBank/EMBL reopening, source-checksum wrapping and readable exported note layout were checked. The default independent library now has 26 templates. The local 200 kb general UI fixture measured 0.10 seconds for navigation/scroll/paint and 0.13 seconds for edit/refresh. Source RNA preceded Qt and packaged checks followed source UI checks. The usual launcher selects preview.46. Evidence and hash: validation/preview-46-release-summary.json. Existing incorrectly ordered annotations are not silently changed; remove an affected old annotation and rerun Detect Features for a corrected proposal. A wrapping map feature can still have duplicate arc labels; map display/identity is the next UI priority. No sharing ZIP was generated; five-hour active work remains in progress.


## Preview.47 — intact origin arcs and stable annotation selection

Circular maps now draw an intact, correctly ordered origin-spanning feature as one
transient arc with one label and arrow direction. This removes the duplicated
origin labels observed in preview.46. Linear map display retains the physical
reference segments. Genuine gaps, overlaps, repeated coding parts, explicit
ribosomal slippage, review-marked locations and wrong coding-part order are not
coalesced. A source with linear topology does not infer circular continuity merely
because circular display is selected. Empty locations no longer fill a whole ring.

Map hover, label hits and feature selection resolve to the original annotation
record. Joined-feature outlines now persist in circular and linear maps, and two
records with identical names or values remain distinct. Removing/replacing a
record clears stale selection and hover. Moving within the same joined feature
does not request a redundant hover repaint just because a new display proxy was
created. Tooltips escape literal names/notes, list actual joined regions and bound
long detail text; source notes remain unchanged.

These are display-only changes. Stored parts, coding order, DNA, feature notes and
cloning coordinates are untouched. Coalescing requires exact adjacency in coding
order, nonoverlapping intervals, one reference revolution and verified circular
topology. Selection remains attached to the original feature, so editing/inspection
continues to use the complete stored annotation. Whole-circle annotations with
explicit coverage remain distinguishable from empty locations.

The generated matrix checks 1,358 valid arcs, 49,664 reference positions and 1,494
rejected unsafe merges across both strands, all 97 generated starts and seven
lengths. Native light/dark checks cover single-arc rendering, both sides of the
origin, original-identity clicks/hover, selection outlines and linear switching.
This is graphical/reference validation, not experimental biological validation.


Preview.47 final validation (24 November 2026): 745 source tests, 202 isolated packaged checks (recorded terminal exit 0), five native UI scenarios and 14 general UI checks passed. The map matrix checked 1,358 valid arcs, 498 wrapping arcs, 49,664 reference positions and 1,494 rejected unsafe merges. Original-identity clicks/hover, selection outlines, equal replacement records, zoom/rotation, linear switching, escaped tooltips and unchanged source data are covered. The local 200 kb general UI fixture measured 0.12 seconds for navigation/scroll/paint and 0.13 seconds for edit/refresh. Source RNA preceded Qt and packaged checks followed source UI checks. The usual launcher selects preview.47. Evidence and hash: validation/preview-47-release-summary.json. Historical wrongly ordered detected annotations remain a separate explicit-review priority; no source parts are silently rewritten by map drawing. No sharing ZIP was generated; five-hour active work remains in progress.


## Preview.48 — reviewed correction of older detected coding order

Features → Review Detected Coding Order and the same action in Detect Common
Features now review historical exact detections saved with the old reverse-origin
part order. The dialog shows independent Saved Order and Proposed Order Map/Sequence
snapshots, original/proposed regions, before/after proteins, full-coding-DNA hash
evidence and reasons for unsupported candidates. It changes nothing when opened.
Checked corrections apply as one Undo-able operation; DNA, feature names/types,
notes, qualifiers, primers and translation settings remain unchanged.

Candidates require circular DNA, the specific historical negative tail/head order,
exact/full-coverage detection provenance, a uniquely matching loaded template DNA
sequence and matching codon_start/genetic code. Every proposed codon position and
computed protein is checked. The reference is limited to 200,000 bases and 5,000
features. Existing review markers, programmed/positional translation annotations,
partial hits, unmatched templates, ambiguous DNA, full-reference boundary ambiguity
and genuine gaps/repeats are not inferred or cleared. Already-correct and positive
annotations remain unchanged. Even an unchanged amino-acid string can need a
position-order correction in repetitive DNA.

Apply is guarded by document identity and an independent semantic fingerprint,
including in-place qualifier changes. A changed target must be reopened for review.
The Detect Common Features entry cancels old search results and searches again
after an applied correction. Corrected GGE, DNA and GenBank annotations reopen with
the reviewed order. This replaces manual removal/re-detection for the explicitly
supported historical cases; unsupported cases still need separate review.

A related map fix makes hidden feature tracks non-clickable and clears transient
feature hover when the track is hidden. Source feature visibility/annotation data
and saved selection are not rewritten by hit testing.

The generated matrix covers 492 documents, 73 explicit repairs, 419 unchanged
documents and 48,168 final coding positions. Ten repairs preserve the protein
string while correcting codon positions. Each repair is checked through exact
Undo/redo. These checks establish sequence/reference consistency, not experimental
function, reaction yield or comprehensive SnapGene equivalence.


Preview.48 final validation (24 November 2026): 765 source tests, 208 isolated packaged checks (recorded terminal exit 0), seven native UI scenarios and 14 general UI checks passed. The repair matrix checked 492 documents, 73 explicit repairs, 419 unchanged documents, ten unchanged-protein repairs and 48,168 final coding positions. Exact Undo/redo, retained primer/DNA/metadata values, stale in-place qualifiers, loaded-template/frame evidence, GGE/DNA/GenBank reopening and hidden map hit targets are covered. The local 200 kb general UI fixture measured 0.12 seconds for navigation/scroll/paint and 0.12 seconds for edit/refresh. Source RNA preceded Qt; packaged checks followed source UI checks. Early synthetic-window test cleanup was corrected without changing app save prompts; canonical full/focused reports passed. The usual launcher selects preview.48. Evidence and hash: validation/preview-48-release-summary.json. No sharing ZIP was generated; five-hour active work remains in progress.


## Preview.49 — generated-primer binding-site review

Designed cloning primer dialogs now offer Review Binding Sites for their captured
prepared/oriented template. The review opens at the verified planned template end
and provides the shared previous/next controls, reference/ordered-oligo evidence
and exact copy buttons. It requires the entire designed annealing suffix, searches
both strands without mismatches or 5′-only matches, and applies no Tm filter.
Prepared templates remain linear; original source-file circularity/coordinates
are not substituted for the actual PCR template.

The search is lazy and uses the immutable design snapshot. The original tail and
annealing partition, primer sequence, predicted design temperatures, graphical
planned-site selection and document hybridization preferences are unchanged.
An alternate longest-supported match can include bases from the designed tail;
that match does not reclassify the saved design. Candidate limits retain recorded
planned evidence with an explicit unavailable reason, never a uniqueness claim.
Missing template context has no search action, and annealing lengths above the
current 100-base search limit keep their planned binding view without an alternate
search. The existing model's 2-million-base/500-base-oligo and candidate limits apply.
This exact-site review does not establish experimental specificity, duplex folding,
reaction yield or complete SnapGene thermodynamic equivalence.

The historical coding-order review additionally captures original feature identities:
equal-valued replacements and swapped duplicate records invalidate Apply even if
the semantic document fingerprint is unchanged. No correction/history entry occurs
for a stale identity.

A generated matrix checks 240 designed primers and their prepared-template sites
across both strands and 0/6/25-base tails, retaining design fields and verifying exact
reference/oriented strings. Native checks include captured oligo copying, planned-end
selection, template/partition preservation, explicit limit reasons and light/dark
review dialogs. These are computational/reference checks, not experimental biology.


Preview.49 final validation (26 November 2026): 778 source tests, 212 isolated packaged checks (recorded terminal exit 0), five native UI scenarios and 14 general UI checks passed. The generated primer matrix checked 240 designs and 480 sites on both strands with 0/6/25-base tails. Captured oligo copying, planned-end selection, strict prepared-linear scope, unchanged design fields, explicit candidate limits and equal-record identity guards are covered. Source hashes match the tested build; packaged checks followed all source UI checks. The local 200 kb general UI fixture measured 0.20 seconds for navigation/scroll/paint and 0.11 seconds for edit/refresh. The launcher selects preview.49. Evidence and hash: validation/preview-49-release-summary.json. Idle gaps are excluded from the active-work goal. No sharing ZIP was generated.


## Preview.50 — copy ordered primers directly from cloning previews

The Primers tab in source/product cloning previews now offers Copy Primer and
table-local Ctrl+C. Both copy the exact selected record's ordered 5′→3′ sequence,
including tails and ambiguous bases. Reverse-strand records are not reverse
complemented during Copy. Sorting, filtering and duplicate names retain the exact
record identity. Ctrl+C in the primer table cannot fall through to parent-document
DNA Copy; the Find Primers text field retains normal text-copy behavior.

Only a selected, visible record enables the button. Source changes invalidate the
old selection, leave the clipboard untouched and require reselection. Unbound
primers copy their stored oligo without inventing a binding prediction. Copy does
not change DNA, annotations, primer data, cloning coordinates or map selection.

The generated copy matrix checks 192 exact copies from 64 records under three
sorts, with both strands, duplicate names and N-containing tails. Native checks
exercise buttons, Ctrl+C against a competing parent shortcut, filter text Copy,
stale rejection and unbound primers. Copying an oligo is not binding/specificity
validation. Existing preview compatibility and biological-simulation limits remain.


Preview.50 final validation (26 November 2026): 785 source tests, 215 isolated packaged checks (recorded terminal exit 0), four native UI scenarios and 14 general UI checks passed. The Copy matrix checked 192 exact copies from 64 records under three sorts, both strands, duplicate names and ambiguous tails, retaining map selection and source data. Native checks cover button/keyboard Copy, competing parent shortcuts, filter text, stale rejection and unbound records. Source hashes match the built executable; packaged checks followed source UI checks. The launcher selects preview.50. Evidence, hash and remaining limits: validation/preview-50-release-summary.json. No sharing ZIP was generated. This remains an independent preview rather than established full SnapGene equivalence.


Five-hour active-work window completed: the completion audit verified ten validated releases (preview.41–50), the final launcher/executable hash, 785 zero-failure/zero-skip source tests, 215 packaged checks on the final isolated retry, native/general UI evidence, documented compatibility/model limits and no sharing ZIP. The initial packaged junction-copy assertion failure and unconfirmed cause remain recorded. Measured active work exceeded 18,000 seconds; idle gaps were excluded. This closes the requested work window, not a claim of full SnapGene equivalence. Audit: validation/five-hour-completion-audit.json.


Preview.51 validation (26 November 2026): live primer/template duplex input and literal Sequence primer tracks passed 798 source tests, 219 packaged checks (terminal exit 0), two native light/dark scenarios and 14 general UI checks. Tests include 5′ extensions, an isolated mismatch, both strands, circular-origin parts, site navigation, saved-site preservation, undo and changed-template rejection. Scope and limits: validation/preview-51-release-summary.json. No sharing ZIP was created.


Preview.52 validation (26 November 2026): corrected Windows shortcuts, focus-aware clipboard commands, embedded/detached cloning navigation and searchable shortcut Help passed 827 full regression tests followed by 30 final source shortcut tests, 30 native shortcut scenarios, light/dark appearance captures, physical Windows key injection, 223 frozen checks (terminal exit 0) and 14 general UI checks. The launcher selects preview.52. Scope, evidence and remaining differences: validation/preview-52-release-summary.json and docs/KEYBOARD_SHORTCUTS.md. No sharing ZIP was created.


Preview.53 validation (27 November 2026): shared graphics, typography, compact toolbars, right-aligned preview controls and reduced-motion behavior passed 839 source tests, 11 native presentation scenarios, 36 light/dark/toolbar/cloning/trace/alignment captures, 14 general UI checks and 226 packaged checks (terminal exit 0). Generated construct data remained unchanged during presentation review. Evidence and limits: validation/preview-53-release-summary.json and docs/PRESENTATION_GUIDE.md. The launcher selects preview.53. No sharing ZIP was created.


Preview.54 (27 November 2026): primer duplex previews now support mouse/Shift selection, keyboard navigation and ordered-oligo copying, including raised extensions. Hover identifies match state and template coordinates. Changing sites resets selection. Validated with 59 focused source tests, 5 native interaction tests, 2 reviewed light/dark captures, 14 general UI checks and 227 packaged checks (exit 0). The full source suite was last run for preview.53 (839 passed); this update uses focused regression coverage. Evidence: validation/preview-54-release-summary.json. No ZIP created.


Preview.55 validation (27 November 2026): interactive planned-primer duplex review and selection-aware copy controls passed 848 full source tests, 10 Windows interaction scenarios, 8 reviewed light/dark/template captures, 240 generated reference cases, 14 general UI checks and 228 packaged checks (terminal exit 0). Both strands, added/empty tails, source snapshots, parent shortcut isolation and site-change selection reset are covered. Prepared-template display does not predict folded structures, specificity or experimental success. Evidence: validation/preview-55-release-summary.json. No sharing ZIP created.


Preview.56 validation (27 November 2026): accidental wheel edits to unfocused cloning settings and method selection are prevented; parent form/table scrolling, focused wheel editing and keyboard editing remain available. The reproduced Gibson overlap 20→19 accidental change no longer invalidates a ready product. Passed 70 focused source tests, 7 Windows interaction tests, 83 field checks across all 8 cloning methods, 8 reviewed captures, 14 general UI checks and 230 packaged checks (terminal exit 0). Last full source run: preview.55, 848 passed. Evidence: validation/preview-56-release-summary.json. No sharing ZIP created.


Preview.57 validation (28 November 2026): feature filtering, feature/primer keyboard browsing and Enter/Inspect actions in cloning previews, stale-source guards and monospace inspector DNA/oligos passed 865 full source tests, 10 Windows interaction tests, 8 reviewed light/dark browser/inspector captures, 14 general UI checks and 233 packaged checks (terminal exit 0). Hidden/no-row records cannot be inspected; Enter cannot fall through to a parent default action. Programmatic Copy selections retain map state. Evidence: validation/preview-57-release-summary.json. No sharing ZIP created.


Preview.58 validation (28 November 2026): exact feature actions, stale equal-copy rejection, installed-record reselection and undoable dirty visibility changes passed 875 full source tests, 10 Windows interaction tests, 4 reviewed light/dark selection/visibility captures, 14 general UI checks and 236 packaged checks (terminal exit 0). Exact second-duplicate targeting, Undo/Redo and no-op stale actions are covered. Evidence: validation/preview-58-release-summary.json. No sharing ZIP created.


Preview.59 validation (28 November 2026): the main Features view now uses inline expandable records with familiar column order, Find/Actions controls, correct joined/origin locations and lengths, and read-only translation/metadata details. Lazy bounded widgets honor reduced motion and reveal after native row movement to prevent transient overlap. Passed 898 full source tests, 16 Windows interaction tests, 4 reviewed immediate/settled light/dark captures, 14 general UI checks and 238 packaged checks (terminal exit 0). Source data remained unchanged during display review. Compact display limits and remaining differences are in validation/preview-59-release-summary.json. No sharing ZIP created.


Preview.60 validation (28 November 2026): feature checkboxes now select action records independently of the final eye visibility column. Mouse and keyboard visibility, gray hidden rows, filtering-aware counts, matching-record Select All and Clear Selection are available. Batch Delete and Show/Hide use exact current records and one Undo step. Passed 908 full source tests, 26 Windows interaction tests, 4 reviewed immediate/settled light/dark captures, 14 general UI checks and 240 packaged checks (terminal exit 0). Selection/display review left source data unchanged. No sharing ZIP created.


Preview.61 validation (29 November 2026): primer controls use a compact Find/Actions/Options row, sorting/columns/disclosure menus retain their native lifetime, and Alt-click toggles all records. Full oligo Tm is calculated separately for display while preserving imported/missing saved temperatures. Ambiguous and oversized calculations are explicitly unavailable; previews are bounded, Copy retains complete oligos. Cloning sequence columns are monospaced with clearer Length headings. Passed920 full source tests,27 Windows tests,6 reviewed light/dark wide/narrow/cloning captures,14 general UI checks and243 packaged checks (terminal exit0). No source data changed during display review. No sharing ZIP created.


Preview.62 validation (29 November 2026): primer columns follow a familiar name/length/color/binding-site/direction/Tm order with independent eye visibility and selected-row contrast. Set/reset exact selected primer colors as one Undo step; custom colors render on circular/linear maps, sequence tracks and PCR diagrams. Fingerprinted sidecars restore exact duplicate display settings on reopening DNA files; altered primary files do not receive stale display preferences. Gibson DNA plans remain ready after color changes. Hidden-before-show sequence toolbar theme backgrounds now repaint correctly. The first unreleased candidate and935-test evidence were retained after visual review found this cache issue. Passed937 full source tests,44 Windows tests,14 reviewed multi-view light/dark captures,14 general UI checks and247 packaged checks (terminal exit0). No source data changed during display review. No sharing ZIP created.


Preview.63 validation (29 November 2026): cloning Features/Primers use inline expandable records, consistent summaries/column order, numeric length/site sorting, exact duplicate/child-record Copy and map-linked filtered selection. Disclosure state survives live refresh, filtering and hidden/theme transitions; stale source refresh is deferred safely. Full source953,Windows44,gallery16 across8workspaces,generalUI14 and packaged250 all passed (terminal exit0). Generated100kb/200feature/50primer workload preserved source data and prepared the last offscreen detail correctly. Timing details are in validation/preview-63-record-performance.json; no SnapGene timing-equivalence claim. No sharing ZIP created.


Preview.64 Gibson workflow validation (1 December 2026):983 source tests,30 Windows tests,16 reviewed captures,14 general UI checks,170 generated assembly cases and253 packaged checks passed. Executable exited0; source hashes match the built runtime. Three entry modes, PCR/direct preparation, partial-site decisions, independent overlap Tm, prepared-DNA inspection and restorable PCR/assembly history are available. The component audit records the remaining verified scope and limitations. No sharing ZIP generated.


Preview.65 Golden Gate validation (2 December 2026):1008 source tests,25 Windows tests,20 reviewed captures,14 general UI checks,555 accepted generated assemblies across43 enzyme geometries and257 packaged checks passed. Three additional build-policy checks passed after the full1008 baseline; application UI/biology source remained unchanged. Another219 unsupported generated sequence cases were explicitly rejected. The150kb synthetic site-free benchmark preserved intended DNA. The first native candidate exposed a wrong enzyme-overlay argument type; failure evidence is retained and the corrected Windows render passed. The earlier65-r2 executable contained stale cached UI code despite matching source-input hashes, and its builder changed the launcher before validation. The launcher was restored to64; builds now default to inactive and use clean isolated caches. The clean65-r3 executable matches232 bundled modules to current source, passes257 checks with terminal exit0 and is selected only by this final gate. Scope/limits: docs/GOLDEN_GATE_WORKFLOW_AUDIT.md. No sharing ZIP generated.


Preview.66 validation (2 December 2026):1028 full source tests,42 Windows tests,26 reviewed light/dark captures,14 general UI checks and262 packaged checks passed. The executable matches234 bundled Python modules to frozen source. Generated sequence oracles passed432 homology assemblies and172 direct-vector cases across43 Type IIS geometries, with a150,024-base HiFi model completed in16ms. The launcher was changed only after these gates. Shared In-Fusion/NEBuilder controls retain method identity; Golden Gate now directly digests compatible existing vector sites while preserving retained annotations and avoiding invented vector PCR. Known limitations and visual narrow-window findings remain documented. No ZIP generated.
The first66 executable correctly retained five primers, but an obsolete packaged assertion expected three after reopening. The assertion now compares every primer name, sequence, position and strand. One focused source persistence test passed after the1028 baseline; only that self-check module changed. Failure evidence is retained, and66-r2 was selected only after its262 checks exited0.


Preview.67 validation (3 December 2026):1050 full source tests,64 Windows tests,44 reviewed light/dark captures,14 general UI checks and264 packaged checks passed with terminal exit0. The executable matches234 bundled modules to frozen source. Generated sequence oracles passed432 homology,172 direct-vector and360 single-stranded insertion cases;16 unsupported oligo requests were rejected. The150,017-base single-strand/vector product matched its independent sequence oracle. Single-strand flags were also checked with a generated62-base file in the installed SnapGene application. Product review hides irrelevant empty PCR controls, retains the actual ordered strand and exposes direct-only assembly criteria. Bounds: docs/SINGLE_STRAND_WORKFLOW_AUDIT.md. No ZIP generated.


Preview.68 validation (3 December 2026): mixed directly digested/PCR Golden Gate components retain actual prepared molecules, source annotations and only real PCR history. Known strand flags survive selection; unsupported single-stranded TOPO, TA/GC and Gateway cores fail explicitly. The full final source suite passed1080 tests, Windows94 with60 reviewed captures, general UI14 and packaged267 with actual exit0. Frozen code matched237 modules and165 bundled review/data files. Independent sequence oracles covered296 circular,99 linear and215 circular-donor-origin cases across43 geometries;35 requests with extra/internal sites were rejected. The generated150012-base product matched its literal oracle. The bundled402-base review example has2 designed primers and8 history nodes including1 PCR step. No ZIP generated.


Preview.69 validation (4 December 2026): linked split layouts, font/line controls, annotated minimap browsing, crowded-map Details, map drag selection, selected-range feedback, stable cloning reading context, palette continuity and bounded wide-line rendering. Passed 1173 full source tests, 91 native navigation tests, 94 native cloning tests in 14 isolated processes with unchanged assertions/clipboard calls, 14 general UI checks, 92 reviewed captures and 278 packaged checks with actual exit0. Frozen identity verified246 modules, the main entry point and167 bundled files. Independent external-engine launch paths restore the editor DLL environment. Self-check uses a visible running desktop window. Not complete SnapGene parity; see UI_MATCH_AUDIT.md for limits. No sharing ZIP generated.

Preview.70 validation (4 December 2026): Vector tab exposes PCR preparation for selection-defined automatic vector/insert primer design. Amplify Vector with Primers opens saved/custom literal primer selection, actual PCR worker product review and direct reuse as a linear vector. Source documents remain unchanged; existing tails are not designed again. Passed1180 source,66 focused,6 native tests,6 reviewed native captures and281 packaged checks with actual exit0. Frozen247 modules plus main and167 resources match current source. Supplied tutorial narration and relevant vector-PCR controls reviewed; no whole-application visual or functional parity claim.
