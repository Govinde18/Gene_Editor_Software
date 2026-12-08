# Preparation, PCR, annotation and translation — preview.5

This update adds bounded, reviewable sequence workflows. It does not establish
complete SnapGene equivalence or experimental success. Work on synthetic or
approved files and check the proposed construct before opening/saving it.

## DNA preparation and end chemistry

**Actions → DNA Preparation and End Chemistry** records whole-molecule Dam, Dcm
and CpG methylation declarations, plus linear-end type, physical overhangs entered
5′→3′ and five-prime phosphate states. Use **unknown** when preparation is unknown.
These are user declarations, not measurements inferred from the DNA sequence.
Apply is undoable; native `.gge` saves and recovery retain the fields. Other
exports do not preserve them. DNA editing resets preparation to unknown. Whole
reverse complementation exchanges the two physical end descriptions.

Restriction-site search/digestion filters the reviewed rules below when state is
declared. Unknown states show potential recognition sites, not confirmed cuts:

- DpnI requires fully Dam-methylated GATC.
- MboI and DpnII are blocked by fully Dam-methylated GATC.
- HpaII and SmaI are blocked by declared CpG methylation.

Other enzyme responses, Dcm-overlap rules, hemi-methylation, mixtures and
individual modified positions are **not** inferred. Hover enzyme names for
supplier/source information and current preparation limitations. Review the
supplier's specific substrate and buffer guidance.

Restriction cloning now has separate post-digest vector/insert dephosphorylation
choices. Fresh cuts are modeled with five-prime phosphates; removing both
fragments' phosphates rejects ordinary ligation. Removing one leaves a nicked
product requiring repair, explicitly reported. Mixed-source product methylation
is unknown. Known whole-insert five-prime phosphorylation also blocks TOPO input.
Homology/Gateway products retain unknown preparation rather than assigning an
unsupported uniform modification state. Golden Gate's file-loaded declarations
are reviewed; PCR preparation is modeled as unmethylated. Site response outside
the reviewed rules remains conditional.

## Expanded TA and GC cloning

Open **Actions → TA Cloning**, then choose **TA** or **GC** in Vector. Open a
circular vector at a boundary/unique blunt cutter, or select an already prepared
linear double-stranded vector core. Enter the oriented insert core without
single-stranded tails and declare vector/insert phosphate preparation.

TA assumes one vector three-prime T and insert three-prime A at each end; GC uses
C and G respectively. The top-strand product retains T + insert + A, or C +
insert + G. A prepared linear core closes into a circular construct. This does
not prove that tailing occurred, model tailing efficiency, or determine a kit's
actual vector-end sequence. Both insert orientations remain possible. Preview
checks preparation assumptions, junction bases and retained complete vector
features. Donor annotations and original primer/colour tracks are not transferred.

## PCR and mutation proposals

The new Actions entries open a local background-calculation window. Each tab
invalidates results when inputs/reference change. Cancel stops calculation; Open
Proposed Product creates an independent unsaved document without editing source DNA.

- **Overlap-Extension PCR:** paste 2–20 ordered FASTA PCR fragments whose terminal
  homology is already present; choose a 12–100 bp minimum. The longest exact
  suffix/prefix match up to 1,000 bp is used at each boundary. Fully contained
  fragments are rejected; total input is limited to 200 kb. The product is linear.
- **Primer-Directed PCR:** provide forward/reverse primers and optional annealing
  lengths (zero means the full primer). Leading non-annealing bases become five-
  prime tails. Each annealing segment must have an exact 8–30 nt three-prime
  anchor, with at most 0–5 mismatches elsewhere. Exactly one inward-facing pair
  must span no more than one template revolution. Primers are limited to 200 nt,
  template to 200 kb and candidate combinations to 20,000. The product substitutes
  primer bases and retains tails; amplification despite mismatches is not assured.
- **Defined Mutation and Primers:** choose a replacement region (one-based,
  inclusive), or set end = start−1 for insertion; empty replacement deletes.
  The tool proposes complementary mutation-spanning primers with 15–40 bp flanks.
  Primers are limited to 150 nt, replacement to 1,000 bp and template to 200 kb.
  This is a desired-sequence/primer proposal, not a kit-specific whole-plasmid PCR
  or ligation simulation. Rotate circular DNA to place edits away from the origin.
- **Silent Restriction-Site Editing:** select a contiguous CDS, enzyme and Add or
  Remove. Search changes one synonymous codon at a time, preserving the translated
  sequence of every annotated CDS, including overlaps. Limits: document 20 kb,
  selected CDS 200 codons and 50 returned candidates. Joined/programmed selected
  CDS are excluded. No candidate does not rule out multi-codon solutions.

PCR products default to unmethylated, blunt, unphosphorylated ends. Source
annotations are not transferred by the PCR product tools. Mutation proposals
maintain supported annotations conservatively; positional translation exceptions
require review. Regulatory/unannotated effects and reaction yield are not assessed.

## Primer analysis

**Tools → Thermodynamic / Degenerate Primer Analysis** accepts IUPAC annealing
segments, optional partner and an unambiguous five-prime cloning tail. The existing
Primers → Analyze tool also uses the new analysis. Tm ranges enumerate up to 256
variants at equal abundance in a 500 nM total primer pool. DNA_NN3/Owczarzy
settings use 50 mM Na, 1.5 mM Mg and 0.2 mM total dNTP.

Primer3 supplies hairpin, self-dimer and cross-dimer thermodynamics at 37 °C for
full oligos up to 60 nt. Reports identify the assessed worst-energy variant and
state the model/concentrations. Cross-pair enumeration is limited to 1,024 pairs;
500 nM per assessed pair is a conservative screening assumption. Longer oligos
receive Tm ranges with structures unavailable, not a false no-structure result.
Internal primer-design heuristic scores remain explicitly approximate; they are
not interchangeable with the new Primer3 thermodynamic reports.

## Enzyme catalogue and custom sets

The catalogue now contains 722 single-cleavage geometries from the bundled table
and installed Biopython/REBASE snapshot. Unsupported double-cut geometries,
selected modification-dependent enzymes and ambiguous orientation cases are
excluded from expansion. The bundled snapshot is not live supplier inventory.
Recognition/cut predictions are checked against Biopython on synthetic DNA;
this does not validate all methylation responses or experimental conditions.

**Enzymes → enzyme panel → Manage Custom Enzyme Sets** saves checked enzymes,
imports/exports portable named JSON sets and retains sets in local settings.
Supplier details are available by hovering names. Existing commercial,
nonredundant, supplier and end-type filters use the expanded supported catalogue.

## Reviewed common motifs and similarity detection

**Features → Detect Common Features → Add Reviewed Starter Motifs** adds five
published definitions: T7, SP6 and T3 promoter/priming motifs, plus M13 forward
and reverse priming motifs. Notes preserve the primary source. This is a small
starter library, not a comprehensive curated gene database. Motif identity alone
does not establish biological activity or primer specificity.

Optional similarity/partial detection uses local affine-gap alignment, both
strands and circular-origin extension. Set 80–100% identity and 50–100% coverage.
Limits: 25 million total alignment cells, 200 kb target, minimum 15 aligned query
bases; best local placement per template/strand only, with tied placements not
enumerated. Exact matching still enumerates all supported exact occurrences.
Non-exact suggestions start unchecked, use `misc_feature`, and show identity and
coverage; review before adding them in one undoable batch. They are not inferred
functional CDS annotations.

## Translation exceptions, slippage and numbering

Double-click a feature to edit ordered one-based joined parts, codon_start,
residue numbering origin, explicit slippage and INSDC overrides such as
`(pos:4..6,aa:Sec)` or `(pos:complement(4..6),aa:Sec)`. Multiple exceptions use one
line per expression. Sec (U), Pyl (O), standard residues and stop overrides are
supported. Each exact local three-base exception must match a complete codon in
the feature's coding order. Invalid/unresolved exceptions suppress that track
with a warning. Up to 50 short exception expressions are accepted.

Programmed slippage requires explicit joined CDS locations, including intentional
overlaps or skipped bases; the app does not predict a slippery motif's mechanism
from a flag alone. Joined parts are entered in coding order, including for reverse
features. Codons remain individually selectable. Line labels and residue hover
details show configurable numbering. DNA edits invalidate programmed exception
interpretation until coordinates are reviewed in the feature editor. Orientation
tools still reject embedded positional exceptions that they cannot safely remap.
Context-dependent genetic codes and arbitrary RNA editing remain unsupported.

## Primary references

- [NEB methylation response table](https://www.neb.com/en/tools-and-resources/selection-charts/dam-dcm-and-cpg-methylation)
- [NEB DpnI/DpnII/MboI comparison](https://www.neb.com/en-us/faqs/what-s-the-difference-between-dpni-dpnii-mboi-and-sau3ai)
- [Thermo Fisher TA cloning manual](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/ta_man.pdf)
- [Lucigen pSMART GC manual](https://cdn.primeweb.fi/www.oligomer.fi/products/Product-Manual-%2840736-1%29.pdf)
- [Primer3 thermodynamic analysis manual](https://primer3.org/manual.html)
- [Biopython restriction engine](https://biopython.org/docs/latest/api/Bio.Restriction.Restriction.html)
- [Promega published sequencing motifs](https://www.promega.com/-/media/files/resources/technical-references/sequencing-primers.pdf)
- [INSDC feature/translation qualifier definitions](https://www.insdc.org/submitting-standards/feature-table/)
