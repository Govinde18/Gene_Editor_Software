# Expanded workflows through preview.31

This is a functional preview with bounded algorithms. It does not establish full
SnapGene equivalence or laboratory validation. Test with known expected constructs.

| Task | Where to find it | What is preserved or checked |
| --- | --- | --- |
| Keep map and sequence visible | Document navigation → Map + Sequence | Linked selections; native display/recovery preference |
| DNA/RNA/protein MSA | Tools → Multiple Sequence Alignment | MUSCLE/MAFFT run locally; row identities and ungapped sequences verified; independent alignment saves/recovery |
| Correct Sanger calls | Tools → Sanger Chromatogram, or open ABI/SCF/.ggetrace | Correct/delete calls, undo/redo, raw amplitudes retained, native saves, Save All, close protection and periodic recovery |
| Assemble sequencing reads | Tools → Assemble Sequencing Reads | Affine overlaps, orientation review, disagreement positions, aligned calls and quality-aware consensus |
| Whole-plasmid review | Read coverage dialog → Whole-plasmid consensus | Circular-origin search, exact minimum-edit paths and explicit insertion/deletion review |
| MultiSite LR proposal | Actions → MultiSite Gateway LR | Select annotated sites and 2–4 ordered entries; inspect product map/report before opening; conflicting crossover declarations rejected |
| Multi-codon silent editing | Actions → Silent Restriction-Site Editing | Up to three synonymous codons; all annotated CDS translations checked before accepting a candidate |
| Protein domains | Protein window → Features / Map | Select, add/edit/remove domains with undo; GenPept feature import/export; multi-record protein import |
| Central primer library | Primers → Primer Database | Add/edit/delete, transactional CSV import, labels/stock/notes, search and reviewed exact-site annotation |
| Public annotations | Features → Detect Common Features | Five published motifs and four versioned public vector features; source citations retained; similarity hits remain putative |
| Bulk annotations and metadata | File → Open Document Overview | Preview exact matches across up to 20 open DNA documents; manually check additions; per-document Undo and changed-source checks |
| Refreshed project search | Edit → Find in Project → Auto-refresh | Optional ten-second refresh includes current unsaved buffers and changed saved files; stale links rechecked before navigation |
| CRISPR guide review | Tools → CRISPR | PAM/strand/circular coordinates; scoped CRISPRscan/MIT scores; local supplied-background mismatch search |
| Public accession import | File → Import NCBI | Explicit DNA/RNA/protein accession requests, followed by a review table; no local sequence upload |
| Evidence figures | Alignment/protein window → Evidence PDF | Complete paginated vector output for chosen columns, residue numbering, light print colours and protein annotations |

## Algorithm and preservation limits

MUSCLE v5.3 and MAFFT v7.526 binaries come from their official releases. Engine
settings also accept compatible installed Clustal Omega/T-Coffee executables;
those adapters have not been validated here. Alignments assume the supplied
orientation. Cancellation terminates the Windows engine job and child processes.

Read assembly accepts 2–30 reads, up to 5 kb each/50 kb total, with a bounded
alignment-cell budget. Equal supported overlaps may remain separate. Known Phred
values weight the consensus only when all contributing calls have known scores;
otherwise majority voting is used and ties become N. This is not trace basecalling
or a statistical variant caller. SCF confidence bytes are retained as source
metadata and are not labelled Phred. Manual corrections clear that call's quality.

Ordinary read placement supports circular-origin crossings. Whole-plasmid review
accepts 1–10 near-full-length consensus sequences on circular references up to
200 kb. Unique 21-mer seeds propose origins; exact Levenshtein paths compare those
candidates. Origin discovery is not exhaustive, and repeats/indels can have
nonunique placements. Inspect disagreements and repeat-associated indels. Quality
filtering controls coverage, while reported identity remains a sequence comparison.
Native workspace payloads are limited to 8 MB; recovery copies to 30 MB.

MultiSite is an annotated-site sequence proposal, not an unrestricted kit model.
Sites must be ordered and appropriately oriented and match numbered attL/attR
families. Shared DNA or a reviewed `gateway_core` qualifier defines the proposed
hybrid sequence; it does not prove biological recombination activity. Review actual
manufacturer maps, reading frames and selection requirements. No reaction yield is
predicted. Only complete source features within retained slices are transferred.

CRISPRscan uses the published 35-base context model trained with T7-expressed
guides/zebrafish. Its five upstream reference results are reproduced. MIT scoring
uses the published mismatch-position formula for canonical 20-base/NGG SpCas9
guides. Other PAM/length combinations have no invented score or cut location.
Off-target search is limited to supplied local backgrounds, up to four
substitutions, and excludes bulges. It is not a genome-wide specificity analysis.
Reference data and MIT license are under `third_party/crispr`.

Unchanged imported GenBank text can be exported from its retained archive. Edited
exports preserve portable record annotations, references, accessions and database
links. Original uncertain/mixed-strand locations are restored only for uniquely
matching, unchanged feature coordinates on unchanged bases. Sequence/orientation
changes invalidate that location archive; unsupported remote features are rejected.
GenBank and SnapGene edited exports do not preserve every proprietary field.
Protein domains retain local contiguous and separated `join`/`order` segments.
Their map blocks and table describe the individual segments. Clicking a domain
selects its segments; Copy concatenates only the selected residues, in the stored
segment order. A normal residue selection, search or alignment-region selection
clears that segmented selection. Editing the protein sequence clears feature
coordinates with Undo support. Imported uncertain `<`/`>` bounds are retained for
export only while the associated sequence and segment coordinates match. They
remain uncertain biological boundaries, even though the display uses bounded
integer coordinates. Remote/reverse protein features and overlapping segments
require explicit review rather than being flattened into an invented domain.

Primer Database → Annotate Selected opens an asynchronous site review.
It displays full ordered oligos, 1-based binding regions (split at circular origins),
strand and estimated Tm. Check only the sites to add; Show Selected Site links to
the target's Sequence view. An Apply creates one Undo step. Missing/ambiguous
primers and existing sites are reported explicitly. The target document is checked
again after calculation and before navigation or Apply; return to the original
document and find sites again if it changed. No bases are edited by annotation.
Full-length exact matches remain the default. The optional 3′-anchored mode
reports unmatched prefixes and limited internal mismatches explicitly; they are
not treated as full-length exact matches. Settings and primer entries in the
preview are snapshots. See the Preview.13 section below for controls and limits.

Public vector templates come from J01749.1, L09137.2, X06403.1 and X52327.1.
Not every source has qualifying complete annotations. Four usable nonredundant
templates are retained; the whole plasmid is never used as a common-feature
template. Original records, hashes and retrieval URLs are included. This remains
a small library requiring user review, rather than a comprehensive catalogue.

See `DISTRIBUTION.md` for unsigned-build, installer, dependency and public-release
requirements. No ZIP is generated unless requested.

## Alignment evidence and annotation preservation

Alignment windows offer Evidence / Annotations and optional low-Phred marking.
Click a cell to inspect its column, known/unknown Phred score and available source
position. Gap cells have neither a source residue nor an invented quality value.
Contig assembly stores original input-call indices, including terminal quality
trimming and reverse-oriented reads. For an older/plain alignment without source
indices, the first column edit records positions in that ungapped input row; it
does not claim to reconstruct missing chromatogram or genomic coordinates.

Keep Columns and Remove All-Gap Columns move sequences, Phred values, source
indices and supported Stockholm tracks together. Undo restores the full previous
state. Native saves and recovery keep those tracks and evidence display settings.
Native alignments are bounded to 30 MB and two million sequence cells. Evidence
can reach the file/recovery size limits before those sequence-cell limits.

Stockholm GF, GS, GR and GC annotations are preserved as file, sequence and
per-column markup, including repeated global comments and supported custom tags.
Posterior-probability PP characters remain markup rather than being re-labelled as
Phred scores. Field semantics follow the [Stockholm 1.0 specification](https://sonnhammer.sbc.su.se/Stockholm.html).
File layout, whitespace and ordinary-comment placement can be normalized; byte-for-
byte source reproduction is not claimed. Limits include 200 rows, 100,000 columns,
50 markup tracks per scope and bounded native metadata. Unsupported annotation
classes or inconsistent track lengths produce a reviewable import error.

Renaming rows or changing columns marks imported annotations for review. Markup
symbols are carried with retained columns, but RNA structures, trees, posterior
scores and descriptive source-coordinate text are not recomputed. Review them
before using an edited alignment in another tool. Exports explicitly warn when a
format would omit quality/source-coordinate/native evidence or when such a review
is pending. Native Save preserves the full supported document; exporting a copy
does not mark the native document saved. Titles/document notes and arbitrary
metadata from formats other than Stockholm remain subject to interchange limits.

If a legacy .ggealign file has readable sequences and inconsistent optional
evidence, Open offers a separate unsaved recovered copy. The original optional
fields are retained as uninterpreted text in `quarantined_metadata`. They are not
used to colour cells, assign qualities or place source residues. Invalid sequence
data and unsupported/oversized files are not silently repaired. Save the recovered
copy to a new native document and retain the original for review.

## Preview.12 PCR and alignment review

PCR lists inward-facing, non-overlapping site-pair proposals rather than choosing
first matches. Select a product when several are possible. Matching is exact at
the 3′ annealed segment; an unmatched 5′ prefix is included in the product, not
assumed to anneal. Ambiguous primer bases fail explicitly. Annealed-segment Tm
is separate from whole-oligo heuristic secondary-structure checks. This workflow
does not model mismatch PCR, overlapping primer protocols, reaction yield or
multiple template revolutions. Limits: 200 kb template, 8–300 nt oligos, at most
200 sites per primer, 10,000 candidate pairs and 1,000 products. Increase minimum
match length to narrow repetitive searches. At least 8 matched bases are required;
short matches are computational candidates, not validated experimental primers.
Fully contained annotations, including hidden and compound features, are remapped.
Features with positional qualifiers that cannot be remapped safely are omitted
with named warnings. Saved translations are removed so they can be recomputed.
Product native metadata records selected coordinates, oligos and template hash.
Source edits invalidate PCR outputs. The older PCR mutagenesis planners are
separate workflows and retain their documented limits.

Alignment review offers Fit width and fixed 40/60/80/120-column blocks, with a
400-column page. Column selections and evidence inspection retain alignment
coordinates during reflow. Native workspace context stores the width choice;
changing it does not change alignment data or mark sequences as edited.

## Preview.13 library-primer review

Use Primer Database → Annotate Selected on Current DNA. Full-length exact remains
the default. Choose 3′-anchored sites / 5′ prefixes for the longest supported
annealed suffix, with 8–100 nt minimum length and optional one internal mismatch.
The terminal bases of the matched segment must match; the unpaired prefix is
reported without claiming it is a designed tail. This does not model all primer
binding chemistry, degenerate oligos, multiple mismatches, bulges or reaction yield.
The review is annotation-only: it does not change the reference bases or introduce
primer-directed mutations. PCR simulation remains a separate, exact-match workflow.

The table reports annealed length, unmatched prefix length, mismatch count and
annealed-segment Tm. Select a row for oriented reference letters and mismatch
positions in the whole ordered oligo. Tailed/mismatched candidates start unchecked;
Check All is an explicit action. Tm defaults are 50 mM sodium, 1.5 mM magnesium,
0.2 mM total dNTP and 500 nM total primer. Unsupported mismatch Tm values are
unavailable. With no threshold these sites remain visible; an enabled threshold
excludes unavailable estimates. These estimates do not establish binding success.

3′-anchored review allows up to 30 library primers on DNA up to 200 kb; exact
review allows 100 on 500 kb. Both are limited to 1,000 sites. Repetitive searches
can hit the shared candidate bound and require a higher match length. Searching
runs in a cancellable local process with a 60-second limit. Changing parameters
clears old evidence. Source changes prevent navigation/application of stale sites.

Only checked sites are added, retaining the complete ordered oligo with annealed
coordinates. One Undo restores both primers and review metadata. Native saves and
recovery retain the latest annotation-review snapshot (not an accumulating audit
log), including reference hash and evidence. This snapshot records the reference
at annotation time; it is not reapplied as current evidence after sequence edits.

## Preview.14 saved primer evidence

Primer Database → View Last Annotation Review opens the latest native
`primer_library_review` snapshot for the current DNA document, without needing
selected library entries. Older documents without that snapshot require a new
reviewed annotation. This is a read-only historical record, not a source of
reapplied primer sites or recalculated binding estimates.

The viewer lists the saved coordinates, strand, annealed length, unmatched prefix,
saved Tm and whether the annotation key (name, oligo, coordinates and strand) is
still present. Select a row for its ordered oligo, saved oriented reference,
mismatch positions and search settings. Hidden annotations still count as present;
renamed, relocated, removed or sequence-changed primer keys count as absent.

Show Saved Region in Sequence requires the original tab to be open/current and
the reference length, letters and topology to match. Matching stored hashes also
require the saved reference letters at every site to agree with the source.
Changing the reference disables navigation immediately when invoked and through
idle refresh. Matching DNA can still be inspected if its saved primers were
removed. Switching/closing the source tab reports unavailable presence, not a
confirmed absence. Copy and TSV export remain available for historical evidence.

TSV includes source hash, availability, current reference status, saved site
coordinates/oligos, annealing evidence and annotation-presence flags. Blank values
represent unavailable Tm or unavailable current-source flags. Circular ends use
1-based unrolled coordinates and may exceed reference length; the UI splits them
at the origin. Formula-like primer names are escaped for spreadsheet review.
Export is a separate artifact and does not alter the DNA or its native save state.

Snapshots are validated before display, with a maximum 8 MB and 1,000 sites.
Malformed versions, coordinates, strings, estimates or internally contradictory
match tracks require a new search. Source files and archived evidence are not
rewritten or repaired by this viewer. It is not a tamper-evident audit log.

## Preview.15 background PCR and product comparison

Run PCR performs a local background site search with progress and Cancel, bounded
by the shared 60-second job timeout. Changing primers, match length or source
invalidates the search and its products. Closing the dialog cancels pending work.
The worker returns compact coordinate/sequence-hash records; the main window
rechecks the current source and reconstructs each proposal before review.

Products compares size, forward/reverse regions, annealed-segment Tm, unmatched
5′ prefix lengths and origin crossing. Rows are initially ordered by size.
Selecting a row selects the same site pair in the dropdown. A unique proposal is
selected automatically; several proposals require an explicit choice. Product
output buttons are unavailable until a current product is selected.

Binding evidence separates ordered oligos, unmatched prefixes, annealed suffixes
and oriented reference letters. Copy Evidence includes source/product hashes and
annotation warnings. Native PCR products retain these records plus source length,
topology, product length and number of compatible proposals. Full source DNA is
not embedded in this new record; linked history retains its documented bounded
snapshots separately. FASTA contains sequence/header only. Product DNA is uppercase;
source letter case is not interpreted as an ambiguous biological base.

IUPAC-ambiguous product bases remain in the sequence. Product GC and Tm are then
unavailable and no melt curve is inferred. Primer annealing estimates still refer
to resolved exact binding segments. Amplification curves remain illustrative from
user-selected efficiency, not measured qPCR or a prediction of reaction yield.

The existing 200 kb template, 300 nt primer, 200 sites per primer, 10,000 candidate
pairs and 1,000 product limits remain. The total proposed product sequence budget
is now 10 million bases; an exceeded budget returns an error rather than partial
choices. Narrow the search or increase minimum match length. This workflow does
not model overlapping primers, multiple template revolutions or mismatch PCR.
FASTA output uses atomic writes and reports destination failures. Cancellation or
failed output does not change source DNA or replace an existing destination.

The selected binding report also appears in the PCR product's Notes, making it
readable after reopening a native save without inspecting metadata directly.

## Preview.16 shared cloning interface

The eight supported cloning methods now share compact stage tabs and a method
selector. Each Vector, Fragment(s) and Product preview offers Map and Sequence.
Sequence inspection is created lazily and uses the existing side-track controls,
translation options, Find, Go To and Copy. Preview objects have no editing engine
and contain independent display copies; inspecting them does not modify source
DNA. Commands that require document editing remain unavailable in a preview.
Enzyme-set changes remain part of the original document's Enzymes controls.

Map and Sequence region selections are linked. A contiguous vector/fragment
selection sets the existing supported cloning inputs. Compound or origin-spanning
source features do not silently become an enclosing cloning interval; explicitly
select a supported contiguous region. Product selections are inspection-only and
do not invalidate a successful assembly preview. Source feature/primer changes
invalidate the product and refresh displayed annotations.

Actions follows the installed Viewer reference by grouping Restriction and
Insertion Cloning, Gateway, Gibson, Golden Gate, In-Fusion, HiFi, TA/GC and TOPO.
Only supported operations appear inside those groups. PCR is available with Ctrl+D.
Dedicated Actions windows return their tool to the embedded method selector when
closed. Cloning computation/chemistry bounds remain as documented for each method.

The installed SnapGene Viewer was inspected for menu/navigation styling without
editing its open documents. The stage/selection design was also compared against
[SnapGene's published Gibson workflow](https://support.snapgene.com/hc/en-us/articles/10384135298196-Simulate-Gibson-Assembly-with-One-Insert).
Shared compact typography, underlined stages, light/dark palettes and scrollable
control panes are implemented independently. Other dialogs and unsupported
functions remain subject to the preview's feature-coverage limitations; this is
not a claim of exact appearance or identical functionality across all of SnapGene.

### Inspect an assembly boundary

Preview a cloning product, then select a junction row. Sequence view highlights
the planner-declared boundary context. Previous/Next cycles through rows; Flank
sets 5–100 bases on each side. Copy Junction includes coordinates, DNA, evidence
and the product fingerprint. Native saves/recovery and product Notes retain
the review. Re-preview after changing a source. Shared homology does not identify
a unique biochemical crossover, and legacy products have no inferred boundaries.

### Reopen saved junction evidence

Open a native assembly product, then choose Actions → Assembly Junction Review.
Select a row to inspect its saved context. Previous/Next and Flank adjust the
preview. Show in Document selects the context in the original DNA tab only when
its letters and topology match. Copy Junction copies the selected evidence;
Export Review writes all junctions as text. A changed or unavailable source is
reported explicitly while the independent snapshot remains inspectable. Older
files without boundary metadata cannot supply inferred junction positions.

### Find a boundary faster

For native products with saved assembly coordinates, click Junctions beside the
Map/Sequence controls or use Actions → Assembly Junction Review. The button is
disabled for changed coordinates and restored by undoing the change. In the
review window, filter by a fragment name or model-evidence text; Previous/Next
visits only matching rows. No matches clears the selection. Export Review always
includes all saved junctions, including filtered-out rows.

### Inspect dense enzyme maps

Circular labels sit outside the feature/primer ring in two columns. Long enzyme
names shorten while retaining their cut coordinate when space permits. Hover
a label or cut marker for full names. Click it to navigate to the recorded cut
in Sequence view. When labels cannot fit, the map shows a hidden-label count and
keeps cut markers; use the Enzymes table for the complete list. Zoom and pan may
move part of the map off screen. Linear labels provide the same hover and click
navigation. These are display changes and do not edit your sequence or cuts.

### Review enzymes beside the DNA

In Sequence view, enzyme names occupy up to six measured label lanes. Hover a
shortened label to read its full names, or right-click to copy the names and cut.
Click a name or strand mark to move to its cut. A +N cuts badge opens all top-
strand cut groups on that DNA line, including omitted labels. Choose Go to Cut
or double-click a row to navigate; Copy List retains complete names. The list
is read only and blocks navigation if its source DNA/topology changes.
Staggered strand marks are displayed on their respective wrapped DNA lines.

### Search and reuse a sequence cut list

Open a +N cuts list, use Review Enzymes on Current Line in the enzyme options,
or right-click an enzyme label and choose Review Enzymes on This Line. Filter
by name or coordinate (all words must match); Ctrl+F focuses the search box.
Previous/Next cycles through matching rows. Copy Selected copies one group;
Copy All includes filtered-out groups and states its scope. Check Keep list open
after navigation to visit several cuts before closing. A changed/unavailable
source blocks navigation and is identified in copied evidence. This snapshot
contains the enzymes displayed when the list opened, not the entire catalogue.

### Review selected enzymes across the entire DNA

Choose Enzymes → Review Enzymes in Entire DNA, or use the command in sequence
enzyme options. This snapshot includes the currently selected enzymes across
all DNA lines. Filter names or coordinates and use Previous/Next, Go to Cut,
Copy Selected or Copy All. Keep list open supports repeated navigation. A cut
chosen while Map is active opens Sequence view at its original coordinate.
The whole-DNA table loads visible rows and accepts at most 200,000 cut groups
and 20 million text characters. Choose a smaller enzyme set if the limit is
exceeded. Current-line review remains available. These lists are read only.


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

### Preview.36: on-demand cloning workspaces and coherent source previews

- My Primers has animated disclosure rows and Expand/Collapse All. Expanded rows
  show the full ordered oligo and explicitly labelled full-oligo properties.
  Copy Primer copies the exact oligo; Columns controls optional table fields.
- Select checkboxes choose records for actions/PCR. Map checkboxes independently
  show/hide records on map and sequence tracks. Show/Hide actions are undoable;
  filtered-out checked records remain selected and their count is shown.
- Equal primer records retain separate editing/deletion identities. Removed or
  replaced stale records cannot fall back to an equal current record.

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


Preview.51 validation (26 November 2026): live primer/template duplex input and literal Sequence primer tracks passed 798 source tests, 219 packaged checks (terminal exit 0), two native light/dark scenarios and 14 general UI checks. Tests include 5′ extensions, an isolated mismatch, both strands, circular-origin parts, site navigation, saved-site preservation, undo and changed-template rejection. Scope and limits: validation/preview-51-release-summary.json. No sharing ZIP was created.


Preview.52 validation (26 November 2026): corrected Windows shortcuts, focus-aware clipboard commands, embedded/detached cloning navigation and searchable shortcut Help passed 827 full regression tests followed by 30 final source shortcut tests, 30 native shortcut scenarios, light/dark appearance captures, physical Windows key injection, 223 frozen checks (terminal exit 0) and 14 general UI checks. The launcher selects preview.52. Scope, evidence and remaining differences: validation/preview-52-release-summary.json and docs/KEYBOARD_SHORTCUTS.md. No sharing ZIP was created.


Preview.53 validation (27 November 2026): shared graphics, typography, compact toolbars, right-aligned preview controls and reduced-motion behavior passed 839 source tests, 11 native presentation scenarios, 36 light/dark/toolbar/cloning/trace/alignment captures, 14 general UI checks and 226 packaged checks (terminal exit 0). Generated construct data remained unchanged during presentation review. Evidence and limits: validation/preview-53-release-summary.json and docs/PRESENTATION_GUIDE.md. The launcher selects preview.53. No sharing ZIP was created.
