"""Public build identity and support information without personal file paths."""
VERSION="0.9.0-preview.81"
WINDOWS_VERSION=(0,9,0,81)
CHANNEL="Preview"
CAPABILITIES="""Govinde Gene Editor is an independent research workbench and a preview release.
It is not affiliated with or endorsed by SnapGene or Dotmatics. File-format names
describe compatibility; complete interoperability is not claimed.

Public GPL builds exclude the ViennaRNA engine: RNA documents and saved structures
remain available, but new folding is unavailable. Feature detection uses the 102
independent templates and never searches another application's installation.

Daily feature review opens in a compact layout with search options on demand,
shorter single-line result rows and full source descriptions when requested.
Library management controls live on the Library tab; compact/full display changes
retain the proposed feature selection, DNA reading context and checked choices.
Large reference parsing is cached in memory with a content checksum; each caller
gets independent templates and source edits are detected on the next load.
Multi-document review uses the same available libraries and exact protein option,
with result filtering, explicit hidden-check counts, recommended selection,
read-only source details, progress, cancellation and Close. All proposals start
unchecked and source-change guards reject stale results. Each affected document
has its own Undo step. Unsaved documents are labelled explicitly. Table check
indicators use matching high-contrast artwork in light and dark themes.

Detect Common Features uses the independent catalogue by default. Open Library
can read an explicitly selected annotated .ftrs/.dna reference without changing
that source. Import only libraries you have permission to reuse. No installed
application's reference database is searched or automatically incorporated.
Short 9–14-base motifs, including Kozak contexts, and IUPAC reference ambiguity
are supported and start unchecked for review. IUPAC-compatible matching is not
reported as literal 100% DNA identity. Libraries support up to 5,000 templates
and eight million stored reference bases. Normal matching remains local/offline.

The independent catalogue includes 102 public-source DNA templates with
traceable accessions, annotated boundaries and source receipts. Library search,
type filters and visible-template check controls support routine browsing.
Complete exact protein recognition identifies eligible ATG CDS templates despite
synonymous codon changes, including reverse-strand and circular-origin hits.
DNA identity and protein identity are reported separately. Approximate DNA
searches use bounded seeded windows for larger comparisons; short or highly
diverged fragments can be missed. Proposed annotations require review and
addition is undoable. Overlapping noncoding/site definitions are reviewed as
alternatives; conflicting promoter directions require an explicit choice.
This catalogue is independent of SnapGene's database.

PCR opens with an annotated template, inline saved/custom primer sequences,
terminal primer choice for a selected region and a named product footer.
Product Map/Sequence/Features/Primers inspection retains complete source features
and primer footprints. Repeated binding sites still require an explicit product
choice. Phosphorylation and blunt/3′ A/3′ G end declarations are retained as
chemistry; unpaired end declarations do not add duplex base pairs. Existing
binding evidence, validation and illustrative curves remain under Analysis.
Export writes preserve an existing destination if output fails. Print review
uses a sequence snapshot, defaults to a contiguous selected region and offers
page preview. Windowed diagnostics rotate in the user's local application data
folder, allowing the application folder to remain read-only.

Typing, pasting and deleting bases in viewing mode opens a reviewed DNA edit.
Insert / Replace Bases accepts plain DNA or a single FASTA/GenBank record,
reverse complement, runs of N and optional pasted annotations. Apply is one
undo step; cancellation and changed-document checks protect the source.
Explicit F2 Edit mode retains direct typing. Read-only cloning previews cannot
use Insert Bases or F2 to edit the hidden source document.
Focus Sequence on Region retains original coordinates, supports both ends of
circular DNA, and excludes hidden middle bases from new drag selections.
Existing selections are retained when focus changes. Focus controls are saved
with native/recovery workspace state. This is sequence viewing; map focus,
draggable focus handles and focus filtering of all annotation tables remain
outside this workflow. Checkboxes, mixed states, radio choices and numeric
step controls have visible glyphs in both themes.

Map/Sequence split layouts offer remembered top-bottom or side-by-side panes.
Map wheel zoom stays anchored to the pointer; navigation hints fade without
older timers erasing newer hints. The annotated minimap supports viewport
dragging and keyboard browsing without changing selected DNA, plus an optional
exact-base DNA hover preview. Font Size offers familiar named sizes and exact
8–24 pt lettering; translations and hit geometry scale together. Wrap to Window
and fixed 10–1000-base line widths have visible controls and survive saved
display state. Zoom follows the focused map/sequence, including read-only
previews. Crowded maps expose a searchable Map Details list with joined/origin
locations and stale-source navigation guards. Palette changes recolor live
annotation/history rows without rebuilding them; an unchanged palette is a
no-op. Initial/restored windows fit a supported desktop work area. These controls
also retain cloning-preview reading position, caret, DNA and valid protein/primer
selection across display-only refreshes of the same input; changed input DNA or
a different source cannot inherit stale inspection context. Neutral navigation
strips use readable checked glyphs in both palettes. These controls
bound cached line images to 8 MB and the per-view line cache to 64 MB; oversized
wide/high-DPI lines paint directly into the visible area. The controls
are independently implemented; exact proprietary graphics, animation timings,
arbitrary split-view pairings and SnapGene Focus-mode filtering are not claimed.

NEBuilder supports a directly used single-stranded oligo with exact terminal
homology to an explicitly opened double-stranded vector. Ordered 5′→3′ DNA is
retained separately from assembly orientation, copied without reverse-order
confusion and stored in source/preparation/assembly history. Both arms are
consumed once; the complementary product sequence is inferred. This bounded
model supports one 31–200 nt oligo and a nonempty payload; same-operation vector
PCR, heteroduplex kinetics, folding and experimental yield are not predicted.
SnapGene and GenBank single-strand declarations survive import/export; known
single strands hide the absent complement and enzyme cuts. Restriction and
double-stranded vector workflows reject an unprepared single-stranded source.

Golden Gate now has staged vector insertion and scarless fragment assembly,
adjustable sequence-preserving fusion windows, configurable enzyme/default
selection, PCR settings, source primer-tail overlays and prepared PCR/digest
inspection. Literal amplicons are digested and joined before the intended
product is accepted. Complete ordered primers and linked source/PCR/digest
history are retained. Compatible circular vectors with one forward and one
reverse Type IIS site are digested directly, retaining the verified backbone;
only the insert receives PCR primers. Other vector regions can be PCR prepared.
Vector-end fusion windows are fixed by direct digestion. Individual donors may
also use existing Type IIS sites or PCR within one staged assembly. Mixed plans
verify actual prepared molecules, retain each fusion once and record only the
PCR steps that were used. Fixed ends remain read-only; PCR junction ends can
be reviewed explicitly. Added fusion bases are disclosed; this mixed mode does
not promise scarless concatenation. Repeated-site vector choices remain incomplete.
File import reuses blank fragment rows and checks capacity before changing any
existing inputs, preventing a full list from overwriting its final row.
Sequence constraints do not reproduce empirical overhang optimization or
predict reaction yield. Missing measured ligation data is explicitly unavailable.

In-Fusion and NEBuilder now share explicit vector/fragment preparation,
source primer overlays, prepared-DNA inspection and restorable method-specific
history. In-Fusion uses length-defined overlaps; HiFi offers separate overlap
Tm and free circular/linear assembly. Optional declared 5′/3′ additions are
reconstructed in PCR tails, not fabricated template binding. Ordinary PCR
preparations record unmethylated/unphosphorylated inputs; direct preparations
retain supported declarations. Reaction chemistry and yield are not predicted.

Gibson now separates single/multiple insertion and vector-free assembly. Each
component is explicitly PCR prepared or used directly. Literal PCR outputs and
all terminal overlaps are checked before joining; circular and linear products,
single-fragment circularization, overlap length/Tm targets, restriction-site
restoration/removal and copied vector orientation are available. Product review
includes prepared DNA, a clickable preparation diagram, ordered primers and
coordinate-backed junctions. Assembly records source/PCR/direct-preparation
snapshots and alternating insert-history colors. DNA matching is an exact
sequence model, not a kinetic/yield prediction or SnapGene thermodynamic clone.
Origin-crossing/external-cut restriction geometry requires a prepared backbone.

Cloning Features/Primers views now use familiar inline expandable records.
Features share joined/origin-aware DNA and translation summaries with the main
editor. Primer rows show length, color, binding site, direction and separately
calculated full oligo Tm; disclosures retain ordered sequence and full Copy.
Options/Alt-click expands/collapses records. Up/Down follows visible records
without stopping in metadata; Enter opens full read-only details. Numeric length
and coordinate sorting preserve exact record identity, including duplicate names.
Map feature selections reveal the corresponding filtered record. Live refreshes
preserve valid expansion/selection; stale disclosures defer their refresh safely.
Expanded cards prepare their text when hidden/offscreen and cancel on collapse;
unchanged HTML refresh preserves selected text. Cloning review remains read-only.

Primer records use a compact Find/Actions/Options toolbar. Options includes
sorting, columns and disclosure controls; Alt-click a disclosure to expand or
collapse all records. Separate selection checks and visibility eyes retain
independent PCR choices and track visibility. Matching Select All preserves checked filtered records;
Clear All removes every check. Edit/Delete/Copy target the highlighted primer.
Full oligo Tm is recalculated for display without changing saved/imported binding
temperatures. It uses application reaction defaults, not SnapGene's binding-duplex
model. Ambiguous and oversized (>10,000 bases) calculations are unavailable.
Disclosures preview the first 300 bases; Copy retains the complete ordered oligo.

Primer columns follow name, length, color, binding site, direction and full oligo
Tm. Eye controls use the same scalable artwork in Features/Primers and retain
contrast when selected. Set Selected Primer Color and Use Strand Colors each
update exact current records as one Undo step. Custom colors appear in circular
and linear maps, sequence tracks and PCR diagrams; mismatch warnings keep their
warning colors. Native projects retain all display settings. DNA-file display
settings are restored in this app from the accompanying fingerprinted primer
sidecar; this does not claim SnapGene-native color metadata export. Matching
sidecar preferences are ignored if the primary file has since changed. Changing
primer display colors preserves a ready Gibson DNA assembly plan.

Sequence toolbars repaint their local theme backgrounds even when the theme
changes before the sequence view is first opened.

Feature checkboxes select records for Actions independently of visibility. Eye
controls show/hide individual records; Space/Enter also work in the eye column.
Selected records persist across filtering and the count includes hidden matches.
Select All Matching adds only filtered records; Clear Selection clears all checks
and the highlighted row. With no checks, Actions use the highlighted row. Batch
Show/Hide and Delete each use one Undo step. Selection alone never edits a file.

Shared presentation uses original scalable line artwork, flat underlined tabs,
neutral restriction-label colors and explicit UI/header fonts. Sequence-entry
and alignment text retain their requested monospace fonts. Map/Sequence
preview controls align at the upper right across cloning workspaces. View →
Toolbars provides icons with text, icons only, text only and compact icon sizes;
the toolbar's context menu exposes the same choices. Appearance preferences are
global and do not change construct data. View → Reduce Motion stops map easing,
sequence navigation flashes and animated primer disclosures while retaining
zoom targets and selected DNA. Normal map easing is 140 ms and sequence hints
fade over 280 ms. These are independent design timings, not measured SnapGene
frame-for-frame animation replication. Native title bars, some specialized
dialog layouts and complete proprietary UI/graphics parity remain different.

Windows shortcut bindings were compared with the installed SnapGene Viewer:
Ctrl+1…6 select Map/Sequence/Enzymes/Features/Primers/History; Ctrl+T adds a feature,
Ctrl+R adds a primer, Ctrl+E chooses enzymes, and Ctrl+Shift+F finds annotations.
Ctrl+[ / ] move between views; Ctrl+Shift+[ / ] and numbered shortcuts navigate
documents or the focused cloning workflow's constructs. Cloning view shortcuts
stay within prepared/product previews. Clipboard commands respect focused text,
primer tables and read-only sequence previews. Reverse-complement Paste preserves
the clipboard and supports Undo. Menus and toolbar share Cut/Copy/Paste/Print actions.
Help provides a searchable summary of installed bindings. F2 toggles editing;
Ctrl+Alt+N creates an empty tab. These two are app-specific commands. Not every
SnapGene window, advanced command, shortcut or gesture is implemented.

Primer input offers a live both-strand duplex preview: matching bases align with
the template; unpaired extensions and mismatches are raised and colored. Sequence
tracks show literal primer bases, selectable tails and full ordered-oligo tooltips.
Preview controls allow a minimum 3′ match and one isolated internal mismatch,
without changing document hybridization settings. No Tm filter is used in input
preview. New/changed oligos use the shown primary site; unchanged saved primers
retain their primary coordinates while browsing. Changed templates block saving.
This bounded matcher does not model gaps or full thermodynamic optimal duplexes;
ambiguous-base predictions are unavailable. Recorded sites show literal evidence
without a specificity claim. Automatic tracks still use document criteria.

Cloning preview primer tables offer Copy Primer and local Ctrl+C for the exact
selected ordered oligo, including 5′ tails and ambiguous bases. Strand does not
reverse the stored sequence. Sorting/filtering and duplicate names preserve record
identity. Stale sources block Copy and require reselection; hidden/no-row selections
disable the action. Filter edits retain normal text Copy. Copy does not change
cloning coordinates, document data or the selected map region, or predict binding.
Designed cloning primer review offers prepared-template binding-site browsing.
The exact full planned annealing suffix is required on either strand, with no
mismatches, 5′-only matches or Tm filter. The intended prepared-template end opens
first. Longest supported matches can include tail bases at alternate sites without
reclassifying the saved design partition. Search limits remain explicit; recorded
evidence is not presented as proof of uniqueness. Review uses the captured design
and leaves template selection, primer sequence, tails and document settings intact.
Historical coding-order Apply also verifies the original feature identities, so
equal-valued replacements or swapped duplicate records invalidate stale review.
Features and Detect Common Features offer explicit review of historical exact
reverse-origin detections. Independent saved/proposed Map and Sequence snapshots
show coding order and protein evidence. Corrections require full current-template
DNA identity and matching translation frame/code; selected parts change as one
undoable operation. DNA, names, notes, primers and translation settings stay intact.
Partial hits, uncertain/programmed annotations, ambiguous/full-circle cases and
changed documents are left unchanged. Equal protein strings still require verified
codon-position order. Hidden feature tracks no longer capture invisible map clicks.
Circular maps draw an intact, correctly ordered origin-spanning feature as one
transient arc and label. Linear views retain reference segments. Genuine gaps,
overlaps, repeated parts, explicit slippage and review-marked locations stay
segmented. Stored features and coding coordinates are unchanged. Compound-feature
hover/selection uses the exact original annotation identity, including equal-name
records; removed/replaced records clear stale state. Tooltips escape plain text
and show actual joined regions. Empty locations no longer look like a whole circle.
Common-feature detection preserves coding-part order for reverse-strand matches
across a circular origin, in both exact and local-alignment searches. New detections
retain verified coding DNA and protein through supported donor preparation and
annotation transfer. Existing annotations are not silently rewritten.
The independent default library now has 102 templates, including source-verified
6xHis, two thrombin-site DNA variants and sacB. Short motif identity does not
establish function; partial/similar matches remain putative and do not inherit
unsupported protein translations. Public sources and annotated boundaries are
recorded with accession, region and source-byte checksums for these additions.
INSDC export normalizes qualifier layout whitespace to avoid unreadable hard-line
breaks while leaving source/native notes unchanged. Import restores layout spaces
inside well-formed source SHA-256 identifiers only; arbitrary notes and malformed
identifiers are not rewritten. Custom application metadata may exceed INSDC's
standard key names and may be ignored by third-party readers.
Primer Details offers previous/next binding-site browsing under the document's
explicit hybridization criteria. The clicked secondary site is preserved, and the
saved primary annotation is shown separately. Read-only snapshots distinguish
recorded coordinates, calculated 3′-anchored matches and display-only 5′ matches.
Aligned oligo/reference evidence shows unmatched ends, mismatches and available
annealed-segment Tm. Browsing never relocates the saved primer or enables settings.
The sequence primer editor links to saved-site review and disables that review
while its oligo text differs from the saved snapshot. Unsupported or excessive
searches retain recorded evidence with a reason; no sites or Tm values are invented.
Sequence translation tracks retain every declared residue, including repeated full
codons sharing a reference position. Coincident residues have separate local rows
and independent hits; numbering, keyboard selection, protein search and coding-DNA
copying use the complete coding-order records. Other lines retain compact sizing.
Very tall annotation blocks paint only visible rows instead of allocating a tall
cached image; every residue remains available for scrolling and selection.
Height-only viewport changes preserve the pixel position instead of snapping to the
top of a DNA block. Inspection does not edit the underlying construct.
Cloning transfer remaps exact local three-base translation exceptions only after
checking retained coding DNA, full base order, complete codons and computed amino
acids. Explicit joined/slippage segments retain their verified coding order.
Bounded readable provenance survives native, DNA and GenBank saves in this app.
Existing review markers, unsupported positional fields and invalid exceptions stay
for review with original expressions and reasons; unstructured notes are unchanged.
Exception parsing rejects oversized endpoints/lengths before expanding positions.
Automatic coding-coordinate transfer is limited to 250,000 coding bases per feature.
Whole-DNA reversal, circular-origin shifts and Golden Gate source flips reuse
verified exception-coordinate transfer. Previews report verified programmed features
and retained review markers. Unsupported absolute positional fields still reject a
real orientation change atomically. In-place annotation edits invalidate the reviewed
Apply snapshot. Explicit repeated codon positions and wrapped qualifier whitespace
retain their parsed coding order through supported save/reopen operations.
Primer navigation reveals the active label and binding DNA together when they
fit. Crowded or origin-spanning sites prioritise the recorded site start without
changing the selected bases or forcing hidden tracks on. Focus is reapplied after
layout settles and cancelled by a new DNA selection, wheel scroll or scrollbar drag.
Lazy cloning Sequence previews retain the exact selected primer record through
first opening and tab return; duplicate names do not substitute another record.
Assembly junction, feature and fragment-region navigation supersede a previous primer
choice, clearing its pending focus and stale active outline.
Circular donor inputs accept one source arc across the origin using start-after-end
coordinates. Map/sequence selections and connected origin feature parts set that
arc. Use selection retains an independent annotated source snapshot. Selected
features, coding order and primary primer sites survive preparation in either
orientation for the homology workflows. Disrupted records are omitted with notes.
Pasted or changed DNA requires reloading a circular source before wrapping; gapped
compound selections cannot silently become a fragment. Vector replacement remains
a non-wrapping interval.
Sequence lines size their annotation rows locally. Pixel scrolling keeps dense
primer/feature/translation blocks reachable without reserving their height on
unrelated DNA lines. Drawing, clicks, selection and the minimap share that geometry.
Fractional display scaling reuses unchanged sequence renders. Amino-acid gutter
numbering uses one label per row. Explicit reading frames remain visible on each line.
Homology products retain intact vector and selected/oriented donor primers and
features. Joined coding-segment order and ordered oligos survive donor reversal.
Annotations disrupted by cloning boundaries are omitted with explanations.
Supported exact exception coordinates are verified before remapping; unsupported
positional qualifiers require review. Unchanged exceptions remain valid. Counts and review notes survive primer renaming and native saving.
Document reopening preserves duplicate primer multiplicity and native history
when merging embedded records with matching primer sidecars.
Golden Gate imports retain copied feature/primer records in source previews.
Reverse-complement and row moves keep annotations and end declarations together.
Intact retained annotations map into successful products using source-row identities,
verified DNA and cut/PCR coordinates, including reordered parts and circular closure.
Cut/interrupted or duplicated-overlap annotations are omitted with counts; positional
unsupported translation qualifiers require review. Edited DNA detaches stale imported records.
Primer records offer animated disclosure, full ordered-sequence details, exact copy
and optional columns. Action checkboxes are independent of map visibility; hidden
checked records are counted. Show/Hide is undoable, and duplicate primers are
edited or removed by record identity. Tm labels describe the full ordered oligo.
DNA documents and cloning method workspaces are created on demand and cached.
Source selectors refresh on opening; donor annotations refresh after import.
Read-only previews keep display colours/hybridization settings current without
dropping valid reaction plans for view-only changes.
Shared cloning workspaces use compact Vector/Fragment/Product stages and linked
read-only Map/Sequence previews across all eight supported cloning methods.
Coordinate-backed junction rows select adjustable product flanks, including circular
closure. Native products retain boundary evidence; changed sources require a new preview.
Boundaries describe planner conventions, not unique biochemical crossovers.
Actions → Assembly Junction Review reopens saved native boundaries in a read-only
Map/Sequence window. Historical evidence stays inspectable after source edits;
navigation to the document requires matching DNA and topology in the original tab.
Native assembly products expose a Junctions button beside document views. A name/
evidence filter narrows review navigation; empty results clear old selections.
Export Review retains all saved junctions regardless of the list filter.
Actions groups those method families; PCR is available with Ctrl+D.
Dense circular maps place outer labels in side columns clear of feature/primer
tracks. Omitted labels retain cut markers; hover reveals full names, and clicking
an enzyme label or marker navigates to its recorded cut. Elision retains positions.
Sequence enzyme labels use font-spaced lanes, bounded widths and a six-row cap.
An overflow badge opens the complete read-only cut list for that DNA line.
Separate strand cut marks survive line boundaries and linear endpoints.
Sequence cut lists support name/coordinate filters, visible-row Previous/Next,
selected/all copy scopes and optional repeated navigation without closing.
Whole-DNA review searches the selected enzyme groups in a lazy read-only table,
limited to 200,000 groups and 20 million text characters. Enzyme search refreshes
when the displayed site set changes.
Cut reviews export all, matching or selected groups as atomic TSV snapshots,
with source name, DNA hash, topology, timestamps and changed-source status.
Primer-track clicks select the displayed hybridization site while edits target
the original primer. Circular split tracks retain the complete binding interval;
sequence clicks link the primer-list row without switching views. Primer labels
stay within the DNA line with font-aware rows and full hover names; active
outlines follow only the clicked site, including its circular-origin halves.
Primer lists filter names/ordered oligos and sort numeric properties without
reordering source records. Cloning previews include read-only searchable Primers
tabs with primary-site selection and double-click detail snapshots.
Gibson and other cloning previews include annotated Map/Sequence/Features views,
map display/zoom controls and vector access to common-feature detection.
Detection results include read-only Map/Sequence inspection of the selected
proposal, notes and provenance before addition. Matches at an existing annotation
region/type/strand start unchecked and identify the retained source annotation.
Visible exact new proposals can be checked together; Uncheck Visible preserves
hidden choices. Partial matches and existing aliases are excluded from bulk checking.
Result filters and Previous/Next use original proposal rows. Checked hidden
proposals are explicitly counted; Add Features retains all checked choices.
Read-only cloning/review previews open feature and primer detail snapshots on
annotation activation. Feature edit/delete commands remain disabled in previews;
normal document annotation editing remains available.
Detected-feature review has resizable notes and a full read-only Details window
with reference DNA and copy controls. Changed sources block stale proposal review.
Feature detection records fresh match scores rather than inheriting template
search evidence. Partial matches retain citations and source notes, remain
putative, and do not inherit full-CDS translation instructions.
Homology tools provide draft primer options with named junction lengths; Cancel
retains the product. Homology/Golden Gate primer details distinguish added tail
and binding DNA with read-only prepared-template inspection and exact copy controls.
Adding designed primers is one Undo step and preserves the molecular plan when
all other source fields match. DNA/feature/chemistry changes still invalidate it.
Supported workflows include DNA editing/maps, features/primers, translations,
restriction/PCR and selected cloning simulations, chromatogram inspection,
bounded DNA/protein alignment, independent RNA documents, indexed project and
open-document search, measured gel calibration, linked construct history,
portable collections, publication exports and local recovery.
PCR review uses a cancellable local background process and a product-comparison
table. Repeated sites require a choice. Binding evidence and source/product hashes
are retained with native products. Ambiguous products have no inferred GC/Tm or
melt curve. This is a sequence proposal, not a reaction-success prediction.
Managed alignment documents include responsive blocks, column navigation, bounded undo, native saves,
Save All and interruption recovery. Trimming does not recalculate alignment.
Read qualities, source-call coordinates and Stockholm markup follow column edits.
The evidence inspector distinguishes Phred values from posterior-probability tags.
Lossy exports require review; invalid legacy evidence can be retained as unverified
text in a separate recovered document without inventing positional information.
Native DNA saves/recovery also retain reading-frame, ORF, display, enzyme-selection
and read-review preferences; these are independent of biological sequence edits.

Important limits for evaluating this release:
• SnapGene DNA and GenBank support is partial. Imported originals are protected;
  save supported document data to a new .gge file or export a separate copy.
• Native .gge/.ggp preserve supported document data. FASTA cannot preserve notes,
  annotations or experiment history. Undo/redo is available only in this session.
• Gateway includes canonical BP/LR and a reviewed 2–4-entry annotated-site LR
  sequence proposal. It does not validate all manufacturer's kit architectures.
  TOPO requires confirmed prepared ends. Golden Gate fidelity requires imported
  measured counts. Cloning models do not simulate reaction chemistry or yield.
• Local DNA/RNA/protein MSA supports bundled MUSCLE/MAFFT. Clustal Omega and
  T-Coffee adapters require compatible separately installed executables and are
  not validated in this release. Input orientation must be supplied by the user.
  Bounded read assembly preserves evidence, excludes ambiguous overlaps and uses
  known Phred values when present. It does not re-basecall raw traces.
• Whole-plasmid verification searches seeded circular-origin candidates and exact
  edit paths. It is not exhaustive for repeats, a variant caller or a guarantee
  that a construct is correct. Ordinary reads support circular-origin placement.
  Quality filtering affects coverage; unknown qualities are reported explicitly.
• CRISPRscan/MIT scores are scoped published models, not efficacy guarantees.
  Off-target review covers only supplied local sequences, up to four substitutions,
  and excludes bulges. It is not a genome-wide off-target search.
• Original SnapGene bytes are archived in native saves and can be exported exactly
  while unchanged. Edited exports regenerate supported packets only; archived
  alignments/history are not interpreted. Native .gge saves retain supported read
  placements and editor context. Recovery is periodic, not every keystroke.
• Construct history has at most 200 linked steps with bounded snapshots; restore
  creates a new document. Gel migration uses a published linear-dsDNA estimate or
  measured standards for the same conditions. Intensity/diffusion are illustrative;
  uncut/plasmid-isolation forms use adjustable illustrative mobility ratios,
  not topology-specific experimental calibration or predicted preparation yields.
• RNA folding uses bounded, pseudoknot-free ViennaRNA predictions, not tertiary
  structure or experimental validation. Alignment interchange preserves named
  rows. Stockholm GF/GS/GR/GC markup and aligned FASTA descriptions are retained
  within preview limits. Other source-format metadata remains partial. Imported
  structures/trees are not recalculated after edits and require review.
• Chemistry uses declared whole-molecule states and selected reviewed enzyme rules;
  unknown states remain conditional. Native .gge retains preparation metadata.
  Default common-feature detection loads 102 independent templates, searches
  automatically and adds checked matches as one Undo step. This is not a
  comprehensive feature database. Similarity hits require
  review. Silent-site search supports up to three synonymous codons with checks
  against annotated CDS translations. Kit-specific mutagenesis reactions
  and unrestricted programmed translation mechanisms are not simulated.
• Edited Sanger calls have undo, native .ggetrace saves, Save All, close protection
  and periodic recovery. Corrections have unknown quality; SCF confidence bytes
  are not assumed to be Phred. Recovery is limited to 30 MB per document.
• GenBank metadata and uncertain positions are retained where coordinates remain
  valid. Sequence/orientation changes invalidate archived location uncertainty.
  Protein maps preserve local joined/ordered domain segments and uncertain bounds;
  remote/reverse protein locations require review. Domain copying excludes gaps.
  NCBI import sends accession IDs, never local sequence data.
• Primer-library annotation uses a background site-by-site preview with explicit
  coordinates, strand, Tm, omitted primers, duplicates and changed-source checks.
  Full-length or 3′-anchored modes expose unmatched prefixes, annealed segments
  and optional single-internal-mismatch evidence. Only checked sites are added.
  Native metadata retains the latest annotation-review snapshot with source hash.
  A read-only saved-review viewer checks reference letters/topology, reports
  missing annotation keys and blocks stale-coordinate navigation. Evidence can
  be copied or exported as TSV; saved estimates are not recalculated.
• Simulations and sequence-property estimates are computational tools. They do
  not establish reaction yield, experimental success or biological validation.

Use this release for evaluation against your own expected sequences and outputs.
See README.md and docs/FEATURE_COVERAGE.md for detailed workflow limits.
"""


def support_information():
    import platform,sys
    import PySide6,Bio
    return {"application":"Govinde Gene Editor","version":VERSION,"channel":CHANNEL,
            "python":platform.python_version(),"pyside":PySide6.__version__,"biopython":Bio.__version__,
            "platform":platform.system()+" "+platform.release(),"packaged":bool(getattr(sys,"frozen",False))}
