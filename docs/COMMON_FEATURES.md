# Detect Common Features

Open **Features → Detect Common Features** from a DNA document, or use the
Detect Features button in a cloning preview. Opening detection searches the
current reference; it does not alter the DNA or add annotations automatically.

The independent built-in catalogue contains **102 independent DNA templates**,
expanded from 26. It includes bacterial and plant-vector replication regions,
promoters, terminators, poly(A) regions, routine selectable markers, fluorescent
reporters, luciferase, GUS, epitope tags, cleavage regions and sequencing sites.
The Library tab can be searched by name, type or source accession. The type
dropdown narrows the list. Check Visible and Uncheck Visible change only the
displayed templates; hidden choices are retained. Find Features searches all
checked templates, including checked templates hidden by the library filter.

Both strands and circular-origin matches are supported. **Detect exact protein
matches for coding features** recognizes complete eligible proteins despite
synonymous codon changes. It checks all six frames, uses the template genetic
code and shows DNA identity separately from protein identity. These matches
start checked, as do complete exact DNA matches, unless an annotation already
covers the same region, type and strand. A matched protein without the template's
terminal stop is explicitly labelled; no stop bases are invented.

Overlapping noncoding/site definitions of the same type are reviewed as
alternatives when they share at least 80% of the shorter interval. One preferred
definition starts checked; other definitions remain available for manual choice.
Promoter definitions that disagree on strand all start unchecked. This prevents
redundant labels being added automatically and makes source disagreements visible.
CDSs and different annotation types are not grouped by this rule. Check Exact
Matches preserves these recommendations; individual checkboxes let you override
them after inspecting the source evidence.

Protein recognition currently requires an unambiguous, contiguous ATG CDS of at
least 30 amino acids with consistent translation information and no programmed
translation exceptions or pseudogene flags. Alternative initiators, very short
tags and excluded CDSs still use DNA detection. Exact protein recognition does
not identify arbitrary protein homologues or prove expression or activity.

For DNA variants or partial features, enable **Include similarity / partial
matches** and set minimum DNA identity and template coverage. These proposed
matches start unchecked and use misc_feature until reviewed. Large comparisons
use exact seed candidates followed by local alignment, with a bounded alignment
budget. Highly diverged or short fragments can be missed; no hit does not prove
absence. Best local matches are reported per template and strand; tied placements
are not exhaustively enumerated. Smaller comparisons use full local alignment.

Select a result to inspect its proposed Map or Sequence annotation and source
evidence. The compact default gives the preview more room; Full descriptions
shows feature types, DNA scores and longer evidence text. Search Options expands
the reference-library, protein and similarity settings without changing current
choices. Library management controls are on the Library tab. Filtered-out
checked proposals remain included in the clearly displayed addition count.
Click **Add N Features** to add the reviewed batch, then save the document.
One Undo removes the batch. Changed source DNA invalidates old search results.

Use Open Library / Save Library to exchange .ggefeatures files. Add Document
Features extracts supported annotations from the current document into the open
library; save that library if you want to reuse it later. This does not yet provide
a persistent custom-feature database managed automatically across sessions.

Public source records, exact annotation boundaries and receipts are bundled under
third_party/common_features. This catalogue is independent of SnapGene's library
and does not establish identical database coverage.


## Explicit reference libraries (preview.81)

Detection uses the 102 independent built-in templates on every computer. No
other application's installation or feature database is searched automatically.
The catalogue includes a public pEGFP-N1 CMV immediate-early promoter interval,
antibiotic-resistance annotations and the published Kozak consensus. The former
1,530-template development configuration depended on an installed proprietary
reference; that automatic integration has been removed from this release.

Open Library also accepts ordinary annotated .ftrs and .dna reference files.
Import only references you have permission to use and redistribute as needed.
Their supported contiguous annotations become templates; unsupported entries are
counted and explained. Use Save Library explicitly to retain an imported/custom
library for later reuse. Reference import is not an implementation of every
proprietary detection setting or programmed translation behavior.

Short reference motifs of 9–14 bases are now detected, including 10-base Kozak
contexts. The independent Kozak consensus GCCRCCATGG accepts A or G for R. IUPAC
reference ambiguity matches only concrete A/C/G/T target bases. These matches
start unchecked, retain their evidence and require individual review; matching a
short context does not establish translation initiation or expression. Ambiguous
coding templates are not given an inherited protein translation claim.

Reference files are limited to 16 MB, saved JSON libraries to 32 MB, and a library
to 5,000 templates / eight million DNA bases. Target and result bounds remain
200,000 reference bases and 5,000 proposed matches. Larger approximate searches
require separated collinear seeds before alignment, have a 250-million-cell
budget and remain cancellable background work. Exact DNA/protein detection is
the default; a no-hit result is not evidence that a function is absent.


## Multi-document review (preview.78)

Open Document Overview uses the same available reference libraries as single-DNA
review, with exact protein recognition enabled. Choose the documents and click
Find Common Features. All proposals start unchecked. Search the result list by
document, feature name, type or coordinates; Ctrl+F focuses that filter. Check
Recommended selects visible complete recommended matches while leaving short
motifs and overlapping alternatives for individual review. Uncheck Visible does
not alter hidden choices. The checked count explicitly includes hidden rows.

Select a row for match/source information or use Details (also double-click) for
a read-only reference snapshot. Add N Annotations adds every checked row,
including hidden rows, with separate Undo in each affected document. Changed or
closed sources invalidate old results before they can be inspected or applied.
Progress, Cancel Search and Close control the background job. Refresh Documents
updates file status; documents without a file path are labelled Unsaved.

Reference parsing uses a two-entry in-memory cache. Each load reads and checksums
the source bytes, so changed content is reloaded even if timestamps are reused.
Each caller receives independent templates; editing an open library does not
change the cached reference. Nothing is automatically written to the reference
file or saved as a personal custom library by this cache.
