# Feature coverage and remaining work

Reviewed against [SnapGene's published feature list](https://www.snapgene.com/features/)
and [reference-alignment workflow](https://www.snapgene.com/guides/introduction-to-snapgene).
This table describes implemented behavior, not a claim of complete equivalence.

| Workflow | Current app | Remaining work |
| --- | --- | --- |
| Dense map labels | Circular side columns clear feature/primer tracks; explicit overflow with retained cut markers; full hover names; exact cut navigation; coordinate-preserving elision; one arc for intact origin joins; original-identity compound-feature hover/selection | Extreme zoom/pan clips off-screen geometry; every label cannot always fit at once |
| Molecule orientation | Whole-document reverse complement and circular start changes; feature/coding-order, primer-site and DNA/history-colour remapping; side-by-side map preview; verified exact local three-base translation-exception remapping; undo/redo | Unsupported positional qualifiers, existing review flags and ambiguous coding order require review; textual coordinates and past audit positions are not rewritten; read alignments are cleared |
| Release usability | Versioned preview identity/support info; modified-document banner/review; DNA/protein Save All with cancellation; source-original protection for rich imports; annotation-first deletion and feature double-click editing | Full release QA, installer/signing, independent broad workflow/compatibility benchmarks and the remaining capabilities listed below |
| Search/navigation | Both-strand IUPAC DNA with circular-origin selection; exact peptide search in visible translations; feature/primer/enzyme name search; Previous/Next with wraparound, F3/Shift+F3; selected peptide FASTA export; cancellable project-folder scans with DNA/protein/feature/primer/document searches, collection records, exports and stale/dirty-result guards | Similarity protein search and chromosome-scale benchmarking |
| Familiar navigation | File/Edit/View/Enzymes/Features/Primers/Actions/Tools/Window/Help; Map/Sequence/Enzymes/Features/Primers/History; shortcuts | Exact proprietary artwork, font metrics and animation timing are not reproduced |
| Sequence display | Font-spaced bounded enzyme lanes, searchable read-only whole-DNA and current-line cut lists (whole-DNA uses lazy rows with explicit snapshot limits) with repeated navigation and selected/all copy scopes, full-name hover/copy and per-strand cross-line/end cut marks; Native/recovery display preferences (frames, ORFs, code, colours, width, enzymes and read filters); responsive full-width sequence, enzyme and primer lanes, features, complete independently selectable CDS residues (including repeated positions), bounded tall-block painting, CDS translation, selectable context-independent NCBI genetic codes, six frames, ORFs/alternative starts, colours, minimap | Context-dependent genetic codes and arbitrary RNA editing; explicit local transl_except and joined-location slippage are supported (see molecular guide) |
| Smooth feedback | Native menu/tooltip effects, eased map zoom, fading position marker, cancellable local alignment processes, busy indicators, paged MSA output | Not every analysis is asynchronous; chromosome-scale performance is not established |
| Read coverage | FASTA/FASTQ/ABI/SCF calls; circular-origin placement, quality filtering, depth/discrepancy review and saved evidence; seeded whole-plasmid consensus verification | Exhaustive repeat-aware circular search, statistical mapping confidence and confirmed variant calling |
| Coverage filtering | Minimum read identity (80% default); equally scoring paths or orientations excluded | No statistical mapping confidence; alternative equally good gap paths are conservatively excluded too |
| Pairwise DNA alignment | Global/local DNA comparison, both query orientations, text export | Spliced alignment and embedded imported SnapGene alignment tracks |
| Protein workspace | Independent documents with joined/ordered domain maps, exact segmented selection/copy, uncertain source bounds, multi-record import, GenPept/native saves/recovery, undo and evidence PDF | Lossless SnapGene protein compatibility; remote/reverse/overlapping domain locations |
| Protein comparison | Cancellable local/global BLOSUM62 affine-gap pairwise alignment; aligned-region selection; text/aligned FASTA export; explicit unresolved residues and coordinate/identity rules | Statistical homology significance, structure alignment, J/U/O/internal-stop scoring, editable alignment tracks |
| Multiple alignment | Local MUSCLE/MAFFT; managed editing/undo; synchronized quality/source-coordinate/Stockholm tracks; evidence inspector; guarded exports; legacy metadata recovery; six interchange formats and evidence PDFs | Clustal Omega/T-Coffee adapters remain unvalidated; arbitrary non-Stockholm metadata, statistical significance and recalculation of imported structures/trees |
| Sanger chromatograms | Four traces; ABI/SCF/native import; call correction/deletion, undo, native saves, Save All, close protection/recovery and bounded evidence-preserving read assembly | Trace re-basecalling, automated peak editing and unrestricted large/repetitive assembly |
| Cloning | Document Junctions entry and name/evidence-filtered navigation; reopenable native junction review with read-only snapshot, guarded document navigation and text export; coordinate-backed junction navigation/copy with circular flanks, native evidence and stale-source guards; staged Gibson/In-Fusion/NEBuilder with literal intermediates and direct single-stranded HiFi oligo insertion, restriction choices, scarless PCR or mixed direct/PCR Golden Gate with actual digest review and conditional measured counts, canonical BP/LR, annotated 2–4-entry MultiSite LR proposals, prepared-end TOPO with donor-feature transfer and TA/GC planning | Full reaction chemistry, unrestricted kit architectures, TOPO repair, bundled empirical ligation data and full SnapGene equivalence |
| DNA preparation | Native declarations for whole-molecule methylation and linear ends; selected reviewed methylation filters; explicit dephosphorylation checks | Position-specific/hemi-methylation, full supplier response tables and reaction chemistry |
| PCR/mutagenesis | Ordered overlap-extension, bounded primer-directed products, desired-edit primer proposals and up-to-three-codon synonymous site search preserving annotated CDS translations | Unrestricted optimization, kit-specific chemistry and unannotated biological effects |
| Enzyme catalogue | 722 supported geometries, snapshot supplier details, persistent/importable/exportable custom sets | Unsupported complex cut geometry, live stock/conditions and exhaustive methylation rules |
| Primer tools | Design/binding, reference Tm, PCR, bounded IUPAC Tm ranges and Primer3 hairpin/dimer reports with optional cloning tails; previous/next binding-site snapshots; strict prepared-template review for designed cloning primers; exact ordered-primer Copy in cloning tables | Unlimited degeneracy, full thermodynamic scoring inside every design routine, and structures for long oligos |
| Features | Manual/joined annotation, 102 independent common-feature DNA templates plus an optional local installed/imported reference (1,530 combined templates on the checked computer) from reviewed motifs/public vectors; exact translated-protein recognition for eligible CDSs; searchable/type-filtered library, separate DNA/protein evidence, exact/similarity review, reverse-origin coding-order review and staged bulk detection | Full SnapGene database coverage, persistent automatic custom-feature storage, exhaustive local placements, alternative-initiator/programmed protein recognition and discontinuous templates |
| Gel | Source-aware digest/PCR/uncut lanes, illustrative plasmid-isolation forms and optional dimer, saved scenes, custom ladders, linear-DNA mobility estimate, measured log-size/distance interpolation and vector export | Plasmid-form spacing/brightness are adjustable illustrations, not measured topology behavior or yields; measured standards are condition-specific with no extrapolation |
| History | Linked edit/cloning/PCR graph with bounded native snapshots; restore to an independent document; session undo/redo | Imported proprietary history interpretation, unrestricted graph size and restored executable undo |
| Recovery | Atomic 45-second checkpoints for DNA/protein/RNA/alignment and edited trace documents; live-session exclusion; reviewed restoration and supported editor context | Per-keystroke journaling, restored executable undo stacks, encrypted storage; 30 MB per copy |
| File compatibility | Native DNA/RNA/protein/alignment/trace, collections and interchange formats; unchanged SnapGene-byte/GenBank-text archives; portable INSDC metadata/references and coordinate-safe uncertain-location restoration | Every proprietary packet, lossless edited opaque exports, remote locations and arbitrary source metadata |

See [workspace guide](WORKSPACE_GUIDE.md) for the preview.8 persistence and export rules.

| Added workflow | Current app | Remaining work |
| --- | --- | --- |
| RNA | Native U-preserving documents, explicit DNA/protein conversions, local ViennaRNA MFE/ensemble, selectable pair arcs and dot-bracket/vector export | Pseudoknots, tertiary structure and biological validation |
| Publication | Vector PDF/SVG, DPI-tagged PNG, complete-region paginated sequence PDF/printing with CDS rows and annotation table | Collision-free arbitrary annotation density and full proprietary layout equivalence |
| Projects | Portable mixed collections, incremental content-checked local index and open-buffer overlays | Shared/cloud collaboration and unbounded projects |

## Using read coverage

1. Open a reference document.
2. Choose **Tools → Read Coverage and Differences**, or enable **Sequence → Display →
   Show Alignment Controls** and click **Read Coverage**.
3. Load one or more FASTA/AB1 files, or paste FASTA reads. AB1 import uses supplied
   calls without quality filtering. Inspect/trim poor-quality calls in the
   chromatogram tool first, then export them to FASTA if needed.
4. Choose minimum identity and click **Review coverage**. Cancel stops only the
   local calculation. Editing input/reference discards the previous result.
5. Click the depth plot or double-click a table row to navigate the reference.
   The coverage window is modeless, so Sequence view remains usable.
6. Click **Show in Sequence** to display accepted reads below the annotated
   reference. The splitter adjusts the two panels. Choose all reads or one read,
   toggle exact-match letters/dots and difference highlighting, then use
   **Previous/Next Difference** to navigate. Click a read base to position the
   reference caret; scrolling/navigating the reference updates the lower panel.
   The reference and depth rows remain pinned when read rows scroll. Difference
   navigation brings a read containing the discrepancy into view.
   Insertions use a **+** marker (hover for inserted bases), and deletions use
   **−**. Insertion columns do not shift reference coordinates. **Clear aligned
   reads** removes the session view; it is also cleared on reference edits.

The lower reference/read arrangement follows the documented
[SnapGene Sanger alignment workflow](https://support.snapgene.com/hc/en-us/articles/10384298841364-Align-Sanger-Reads-to-a-Reference-Sequence).
Our panel does not expand AB1 peak traces inline; use the chromatogram tool for
trace inspection. Existing imported SnapGene alignment packets are not read.

Coordinates in tables/CSV are 1-based inclusive; insertions are reported after a
reference coordinate (0 means before the first base). Read identity includes
internal gap bases in its denominator but excludes unsequenced reference flanks.
Coverage counts aligned A/C/G/T calls at unambiguous reference bases, including
substitutions; deletions and unresolved bases contribute no depth. It counts
reads, not independent molecules. No sequencing-quality threshold is applied.
These are alignment observations, not a validated variant or construct verdict.

The full read is aligned with affine gaps (match +2, mismatch −1, gap open −5,
extension −0.5), with free reference flanks. Nonunique optimal alignment paths,
including ambiguous indel placement, are excluded. The limit is 30 reads and 25
million total alignment cells across both orientations; jobs time out at 60 s.
Reference length is limited to 200,000 bases, individual reads to 20,000 bases,
and total read input to 100,000 bases.
Reports show up to 1,000 rows per table; CSV includes every depth and difference
record. MSA pages show 400 columns each; export always contains the full alignment.

For a reproducible example, open `examples/coverage_reference.fasta` and load
`examples/coverage_reads.fasta`. This seeded random synthetic example has 190/350
covered bases, 50 bases with depth 2, and one substitution observation. It is not a
biological construct. All calculations run locally; no remote analysis is used.

Algorithms: [Biopython pairwise alignment documentation](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html).
Computational regression checks do not establish wet-lab outcomes.

## Staged cloning tools

See the [expanded cloning guide](CLONING_GUIDE.md) for the current controls,
preparation conventions, measured-count schema, method references and limits.
Actions opens Gibson, In-Fusion, Restriction, TA, Golden Gate, NEBuilder HiFi,
Gateway or TOPO. Review source maps, then Preview Product and Assemble into an
independent unsaved document. Changing source inputs invalidates the old preview.

Gibson/In-Fusion/NEBuilder support exact per-junction overlap lengths, retained
or PCR-prepared vector backbones, downstream or split primer tails, and whole
prepared linear backbones. Prepared PCR fragments must reconstruct the intended
product exactly. Gibson/In-Fusion retain the explicitly labeled legacy per-primer
convention. The methods share sequence-level homology arithmetic, not simulated
reaction chemistry. Primer Tm and length warnings are included in reports.

Restriction cloning requires explicit fragment/orientation selection from
compatible pairs. Golden Gate supports prepared Type IIS fragments or PCR primer
preparation, template-end reuse or added fusion bases, unique linear/circular
ordering and imported measured-count assessment. No empirical matrix or empirical
overhang optimization is bundled. Gateway handles annotated canonical BP/LR att1/
att2 sites. TOPO handles user-confirmed prepared blunt, TA and directional ends.
TA remains a simplified assumed-end model. These are bounded computational tools;
no full SnapGene equivalence or prediction of reaction success is claimed.

### New molecular workflows

See [preparation/PCR/annotation/translation guide](MOLECULAR_GUIDE.md). Preview.5
adds TA/GC core/tail planning, native declared chemistry, selected methylation-aware
restriction rules, explicit dephosphorylation, overlap-extension and primer-directed
PCR, desired mutation/primer proposals, one-codon synonymous site search, Primer3
reports, a 722-enzyme supported catalogue and custom sets. Contextual/partial DNA
modification, full reaction chemistry and kit-specific mutagenesis remain outside
these models.

### Anneal oligonucleotides

**Actions → Anneal Oligos** accepts a top oligo and bottom oligo, each entered
5′ to 3′. The reverse complement of the bottom oligo must have an exact
suffix-to-prefix overlap with the top oligo of at least two bases. The preview
shows the resulting linear sequence, overlap length, nearest-neighbour Tm
estimate and exposed 5′ overhang lengths. The optional **Fill in 5′ overhangs**
setting colors the terminal fill-in regions red and records the modeled operation
in the new document comments. Both oligos are limited to 1,000 unambiguous
A/C/G/T bases. This model does not predict enzyme compatibility, polymerase
conditions, reaction yield or experimental success.

## Custom common-feature detection

Features → Detect Common Features opens the custom library tool. Add Document
Features learns supported annotations from the current DNA. Save Library writes
a portable `.ggefeatures` file; Open Library loads it for future sessions/sharing.
Within the app session, the library remains available across target documents.
Select templates and Find Features, review candidate annotations, then Add Selected
Features. The batch is one undoable operation. Editing the target cancels a running
search and clears candidate results. Searches run locally in a cancellable process.

Templates require 15–50,000 unambiguous bases. Both strands are checked; circular
matches are represented with joined coordinates. Palindromes are reported once,
in forward orientation. Existing matching annotations are excluded. Discontinuous
compound source features are rejected; contiguous or circular-origin templates
are supported. Limits: 1,000 templates, 2 million stored bases, 200,000 target bases
and 5,000 new matches. This is an exact-match tool using your own saved features;
The default library combines reviewed short motifs and public-vector annotations
(102 independent DNA templates, plus optional local references); SnapGene's full curated database is not included. Complete protein recognition for eligible CDSs and optional bounded DNA similarity detection are described in [Common Features](COMMON_FEATURES.md).

## Genetic codes

### Sidebar dropdowns

Sequence sidebar toggles now have adjacent dropdown arrows. Translation choices
include ORFs Only, each signed frame individually, top/bottom/all frame groups,
ORF Summary and Translation Options. ORF-only residues are selectable through the
same codon interaction as annotated proteins. The options dialog controls minimum
codon length including stop, required starts, genetic-code alternative starts and
default genetic code. Predictions terminate at an in-frame stop; a no-start mode
includes linear left-edge fragments. No-start circular predictions require a
preceding stop. Stop-free circular revolutions are not reported as bounded ORFs.

The primer dropdown opens an undoable per-document hybridization preview. Exact
3′ anchors, one optional isolated internal mismatch, minimum annealing Tm and
additional 5′-only sites are supported. Both strands and circular-origin sites are
drawn; 5′-only sites are explicitly marked and excluded from the primary PCR site.
Mismatch Tm uses Biopython DNA_IMM1 where available; no complete hybridization
kinetics or experimental success prediction is provided. Limits: 2 million target
bases, 500 primer bases, 5,000 seed candidates and fewer than 1,000 retained sites
per primer. Ambiguous primers are not interpreted thermodynamically. Save .gge to
retain parameters. Existing bound sites remain unchanged until parameters apply.

The enzyme dropdown shares the document's existing set/table/map/sequence state.
Commercial, nonredundant commercial, NEB, Thermo Fisher and Golden Gate sets use
only supported bundled enzymes. Supplier assignments use the installed Biopython
snapshot; this is not the complete SnapGene catalogue or live stock information.
Equivalent recognition/cut/methylation categories share a representative; enzymes
with distinct cuts remain separate. Detailed supplier conditions are not modelled.

Colour menus provide history, custom DNA, GC-content, purine/pyrimidine and base
colours. Custom regions have strand controls, map/sequence drawing, coordinate
maintenance, native persistence and undo. History colours mark locally inserted
or replaced DNA that survives subsequent edits. Imported history provenance and
cloning-source ancestry are not reconstructed. Custom colours and hybridization
settings are retained only in .gge, not exported to other formats. Map Display
shares enzyme, primer and custom/history colour controls with Sequence.

Sequence feature bars select their exact nucleotide segments without switching
views. Amino-acid rows sit beneath the nucleotide strands and support single
residue, drag, Shift-click and arrow-key selections linked to exact codon bases.
Reverse-strand, joined and origin-spanning CDS codons retain their coding order.
Ctrl+C copies the selected peptide; the context menu also copies coding/reference
DNA or selects the entire translation. These are read-only protein selections;
editing the underlying DNA requires a contiguous DNA-row selection. Use Actions →
Make Protein for an independent editable protein document. Every DNA document shows a
selectable full-length +1 frame by default, alongside its annotated protein rows.
The Translations toolbar menu has features-only, full +1, top three, bottom three
and all-six-frame presets. Features explicitly carrying a protein translation and
peptide feature types are translated too; generic gene/noncoding labels alone do
not establish a coding frame. A whole-sequence translation is an inspection aid,
not a prediction that every region is expressed as protein. Terminal fragments
shorter than a full triplet are not drawn as amino acids.

Sequence → Display → Translation and ORF Options → Genetic Code selects the
default code for the view. CDS `transl_table` qualifiers override that default.
An initial recognized CDS start codon at codon_start=1 is shown as methionine.
Whole-sequence frame translation uses ordinary codon meanings. The alternative
starts option affects ORF discovery; ATG-only starts remain the default. The ORF
tool has its own code/start controls and saves the code in added CDS annotations.

Definitions are from Biopython's [NCBI genetic-code tables](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi).
Context-dependent codes 27/28/31 remain unsupported. Explicit INSDC codon
overrides and joined-location slippage are now interpreted. Unresolved or
invalid exception coordinates omit the affected track with a warning.
Fuzzy/partial location metadata remains subject to the documented format limits.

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

- Primer viewing: native animated disclosure, full ordered-sequence details,
  optional columns, exact copy, independent action and map checkboxes, hidden
  selection counts and undoable visibility. Duplicate record actions use identity.
- This remains an independent preview, not complete SnapGene equivalence. The
  primary-site field is not an exhaustive alternate-site list. Full-oligo Tm is
  explicitly distinguished from the annealing Tm of a cloning primer binding segment.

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


Preview.64 Gibson workflow: three documented entry modes, direct/PCR component preparation, linear/circular and single-fragment assembly, per-junction minimum length/Tm, restriction partial-site policies, explicit repeated-cut selection, copied vector orientation/sources, prepared-DNA inspection, PCR-linked restorable history and alternating insert-history colours. See [component audit](GIBSON_WORKFLOW_AUDIT.md). Full hidden licensed behaviour and proprietary thermodynamics remain unverified.
