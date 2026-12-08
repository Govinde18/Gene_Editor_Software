# Workspace features and limits: preview.8

## Gels

Open Gel Simulation from the Gel tab. Choose a DNA source for each lane, then
select uncut, digestion, PCR, Plasmid isolation or manual fragment sizes. Circular
DNA without active cutters shows an illustrative supercoiled band. Plasmid isolation
shows supercoiled, linear and nicked/open-circular forms; Plasmid Forms controls
optional dimers and illustrative mobility/brightness. Save Gel retains the scene,
source snapshots and settings as `.ggegel`. Generic ladders are schematic size
sets. See [Gel Simulation](GEL_SIMULATION.md) for controls and model limits.

Measured Standards accepts at least three distinct known sizes and their measured
migration distances in millimetres, plus the source and gel conditions. Migration
is interpolated linearly against log10(fragment size), strictly within the measured
size range. Calibration is embedded in saved gels; JSON calibration import is also
available. Do not transfer a curve to different conditions. Band intensity and
diffusion remain illustrative; circular, nicked and supercoiled conformations are
not calibrated by a linear-DNA ladder. No experimental yield is predicted.

## Linked history and recovery

History → Linked Constructs records edit and selected cloning/PCR product steps.
Save Construct Step creates a named checkpoint. Select a node and Restore as New
Document to inspect an earlier construct without replacing the current one.
Native `.gge` saves and collections preserve the graph. There are at most 200
steps; compressed snapshots are bounded, and older snapshots can be retired while
their labels and links remain. Restorable nodes are identified in the graph.
Executable undo/redo remains specific to the current session. Imported SnapGene
history is archived, not converted into this graph.

Native saves and recovery retain supported reference read placements, caret,
selection and selected tab. Reference edits clear stale placements; undo can
restore the previous supported context. Clean DNA documents with alignment or
selection context can also receive recovery checkpoints. RNA documents participate
in periodic recovery. Managed alignment documents now participate in recovery too,
including clean documents whose selected row/columns have changed. Restored copies
open independently and require a native save. Undo history remains session-only.

## Returning to the same DNA view

Save to native `.gge` to retain reading-frame presets, annotated translations, ORF
settings and minimum length, genetic code, three-letter amino acids, track/minimap
visibility, colour mode, line width, search text/mode, map visibility switches,
checked enzymes and read-review filters. The selected read can remain remembered
even while the alignment panel is hidden. Display choices are separate from DNA
edits and do not mark the sequence as modified. Press Save to keep changed views
for normal reopening; closing normally without saving does not persist new choices.
Periodic recovery also checkpoints clean documents with changed display choices.
Other export formats do not store these application-specific preferences.

A custom enzyme-set name unavailable on another computer is shown as Saved Document
Selection, retaining the supported checked enzymes without installing a global set.
Unavailable enzymes are reported. Native files saved before this update remain
readable; files without display metadata use the existing view defaults. Edit mode
is not automatically enabled, and global theme, exact window geometry, map zoom/pan
and scrollbar pixel positions are not part of this document display snapshot.

## Files and projects

Unchanged imported `.dna` files can be exported byte for byte. Native saves retain
the original packet archive. After document changes, `.dna` export writes supported
data; opaque original packets remain in the native archive and are not copied as
if they still described the edited sequence.

Added formats: EMBL and FASTQ DNA; GenPept and Swiss-Prot protein import; Clustal,
Stockholm, relaxed PHYLIP, Nexus and aligned FASTA through a separate alignment
viewer. `.ggealign` stores named aligned rows and molecule type. Review inferred
type for ambiguous alphabets. Standard alignment formats can lose source metadata.
Alignment documents support Save/Save As, Save All, close cancellation, row names,
undo/redo, keeping a column range and removing columns made entirely of gaps.
These edits preserve the existing alignment; they do not run a new alignment.
Use First/Last Column and Select for exact ranges, or select residues within a
displayed row block. Copy Columns includes the chosen columns from every row as
aligned FASTA, even across display pages. Gap positions are distinguished from
ungapped residue positions. Asterisks indicate identical symbols, not statistical
confidence. Names must be unique and single-line. DNA/RNA/protein declarations
must agree with the stored alphabet; ambiguous alphabets still require review.
Native `.ggealign` remembers the selected row/range. Save/Convert writes a separate
standard-format copy and does not clear native unsaved status. Undo is bounded to
30 states / 16 MB; interruption recovery retains current content, not undo commands.
Use Open Alignment Document after an MSA calculation to retain its result in this
workspace. Editing the MSA input later does not modify the independent document.
Project document-name search includes saved native and open/unsaved alignments;
gapped sequence-pattern search inside alignment documents is not implemented.
FASTQ export requires unchanged original quality-bearing sequence; edits do not
invent quality values. GenPept/Swiss-Prot domains are not rendered as protein
feature tracks.

Save Open Documents as Collection writes a portable `.ggecollection` containing
DNA, RNA, protein and alignment documents. Opening it offers independent unsaved
copies, up to 20 at once. This does not save individual source files.

Project Search can include open/unsaved buffers and an incremental local index.
Open buffers replace saved-file hits for their source paths. Search supports DNA,
RNA, protein, feature, primer and document-name modes. File content is rechecked
before navigation, and changed results require a new search. Limits and unreadable
files are reported rather than silently treated as a complete search. Generated
folders and links are excluded. The local cache is not an authoritative document.

## RNA and structures

The dedicated RNA workspace retains U, supports notes, native `.ggrna` saving and
explicit DNA transcription/conversion. Local ViennaRNA folding reports MFE,
dot-bracket structure, paired positions, centroid and pair probabilities, with
temperature and monovalent-salt controls. The interactive structure drawing links
selected positions to the RNA text. Folding requires unambiguous A/C/G/U and is
limited to 1,000 bases for ensemble calculations or 2,000 for MFE only. The model
is a single pseudoknot-free strand; tertiary structures, pseudoknots, kinetics and
biological activity are not validated. Editing RNA clears old predictions.

## Publication output

Export Publication Figure supports SVG/PDF vector figures and resolution-tagged
PNG. Map figures fit the complete map; other figures retain their displayed theme
and view. Complete annotated sequence output paginates the chosen region with
searchable DNA text, CDS translation rows and an annotation coordinate table.
Choose page orientation, bases per line and font size, then review the result.
Crowded translation rows are limited to eight per block with an explicit warning;
use narrower regions for complete detail. The annotation table retains overlapping
feature coordinates. Native printing uses the same sequence renderer.

References: [ViennaRNA model documentation](https://www.tbi.univie.ac.at/RNA/ViennaRNA/doc/html/api/eval.html),
[NEB N3200 ladder](https://www.neb.com/en-us/products/n3200-1-kb-plus-dna-ladder).
RNA prediction uses the ViennaRNA Package by Ronny Lorenz and colleagues,
Institute for Theoretical Chemistry, University of Vienna. The dependency's
bundled license includes credit and redistribution conditions, including restrictions
on fee-based redistribution; review it before commercial distribution.
These computational checks do not constitute wet-lab validation or full SnapGene parity.
