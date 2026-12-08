# Gibson workflow comparison and verification

Reference reviewed 1 December 2026: the installed SnapGene Viewer exposes the
three Gibson action entries but marks simulation commands with a license lock.
No trial, activation, license bypass or reference-document edits were performed.
The simulation dialogs therefore use SnapGene's official illustrated guides as
the reference, rather than an unverified claim about hidden licensed controls.

- [One insert](https://support.snapgene.com/hc/en-us/articles/10384135298196-Simulate-Gibson-Assembly-with-One-Insert)
- [Multiple inserts](https://support.snapgene.com/hc/en-us/articles/10384148917268-Simulate-Gibson-Assembly-with-Multiple-Inserts)
- [Fragment circularization](https://support.snapgene.com/hc/en-us/articles/10384088166548-Circularize-a-Fragment-by-Gibson-Assembly)

## Documented component checklist

| Component | Implementation and evidence |
| --- | --- |
| Three entry points | Actions → Gibson: Insert Fragment, Insert Multiple Fragments, Assemble Multiple Fragments; matching workflow selector |
| Vector / Fragments / Product stages | Existing linked map, sequence, feature and primer views retained; vector stage hidden for vector-free assembly |
| Initial insertion/replacement selection | Existing main-document selection/caret initializes the vector controls; free assembly seeds the first fragment from the current document/selection |
| Vector source | Current document, copied open document, recent file or Browse; source document remains unchanged |
| Vector orientation | Reverse complement applies to the prepared vector and its supported annotations, retaining ordered primer sequences |
| Vector opening | Position, range replacement, one/two restriction sites, full-length prepared linear vector; repeated enzyme sites require an explicit cut choice |
| Partial restriction-site decisions | Independent left/right Keep, Regenerate, Remove; restored bases occur in insert primer tails and PCR output, not fabricated template binding |
| Fragment sources | Open/recent files, Browse, selection, pasted DNA; batch file browse/drop parses all sources before changing inputs |
| Fragment count and order | Fragment selector, +/−, Number of Fragments, Order of Fragments with multi-selection movement; existing entries are retained when returning to insertion modes |
| Fragment region and orientation | Map/feature or sequence selection, explicit coordinates and reverse complement, including supported circular donor selections |
| Fragment preparation | Per-fragment PCR template or directly prepared DNA; direct DNA receives no invented tails |
| Primer settings | PCR target Tm, annealing bounds, minimum overlap length/Tm; per-junction length/Tm overrides and allocation choices |
| Primer names | Editable on selected fragment and in Product; names propagate to reports, copied/exported data, product primers and PCR history snapshots |
| Planned source primers | Preview-only overlays show designed primers on the original donor and PCR-vector coordinates, including reversed/origin-wrapped selections; generated names appear in Fragment fields; source records are unchanged |
| Product topology | Circular insertion; circular or linear vector-free assembly; single-fragment circularization by PCR or existing terminal homology |
| Assembly simulation | Reconstruct every PCR product using forward tail + template + reverse-complemented reverse tail; check each literal overlap, consume it once, verify circular closure |
| Intermediate review | Prepared-component table and clickable diagram; read-only prepared-DNA map/sequence/primer inspection |
| Fusion review | Coordinate-backed boundary table, Previous/Next/Copy and selected flanking sequence; existing selectable translations retained |
| Product creation | Assemble creates an independent unsaved construct; stale source/product checks block old proposals |
| PCR/assembly history | Restorable full input → selected/oriented template → PCR/direct preparation → assembly graph; prepared PCR molecules retain verified source features, with ordered primers in PCR snapshots |
| History colours | Alternating red/blue insert-origin regions; enabled on product preview map, retained in native data |
| Primer ordering/export | FASTA export plus complete tab-separated primer data for ordering, including 5′ tails |

## Scientific and compatibility boundaries

This is a bounded exact-sequence model, not a reproduction of SnapGene's
proprietary thermodynamics. Tm uses the application's existing DNA_NN3/Owczarzy
reaction defaults. Overlap design searches 15–60 bp and fails explicitly if the
requested temperature cannot be met. Direct fragments use the longest matching
terminal overlap within that range; arbitrary repeat ambiguity is not resolved.
Inputs are limited to 200,000 total bases, ten inserts (or ten free fragments),
unambiguous DNA and fragments at least 40 bp. These bounds are explicit failures.

Restriction preparation is represented by declared top-strand boundaries and
explicitly restored/removed bases. Exonuclease processivity, polishing kinetics,
side products, yield and experimental success are not predicted. Sites crossing
the source origin or cutting outside the recognition sequence require an
explicitly prepared linear vector. Uncertain/unsupported annotation coordinates
remain review states under the existing transfer rules.

The illustrated workflow components above are covered; complete hidden licensed
behaviour, identical fonts/animation timing and lossless proprietary history
interchange are **not verified**. Do not describe this release as full SnapGene
equivalence. Runtime test reports and reviewed captures accompany the build.
