# Cloning workflows and review guide

Open these tools from **Actions**. All use staged source/product views. Preview
calculates a proposed construct; Assemble opens an independent unsaved document.
Changing inputs clears the old preview. Source documents are not modified.
These are bounded sequence models, not predictions of reaction yield or success.

## Everyday PCR workspace — preview.75

Actions → PCR opens on an annotated Template with saved/custom primer controls
below it. Select a region and use Choose PCR Primers for terminal 18–35 nt
oligos near a chosen Tm. The site review still enumerates compatible products;
repeated sites require an explicit choice. Saved primers can be selected in
Sequence or Primers view. The current document supplies the template.

Product offers read-only Map/Sequence/Features/Primers inspection, including
complete retained source features and primer footprints. Name the product,
declare 5′ phosphorylation and blunt/3′ A/3′ G ends, then click PCR to open it.
Overhang declarations describe unpaired chemistry; they do not add duplex base
pairs to the displayed sequence length. Native .gge preserves these declarations.
Existing binding evidence, product tables, validation and illustrative curves
remain under Analysis. Template/source edits invalidate the old product.

The interface follows the functional organization in the official
[PCR guide](https://support.snapgene.com/hc/en-us/articles/10384147948436-PCR).
It does not implement every SnapGene PCR option or experimental kinetics.

## Gibson Assembly — preview.64

Choose **Insert Fragment**, **Insert Multiple Fragments** or **Assemble Multiple
Fragments** under Actions → Gibson Assembly. The workflow selector has the same
choices. Single insertion opens Vector → Fragment → Product; multiple insertion
uses a fragment selector and +/− controls; vector-free assembly hides Vector.

Choose a vector from the current/open documents, Recent files or Browse. Set its
orientation and opening/replacement region. Restriction opening has explicit cut
choices for enzymes with repeated sites and independent left/right **Keep partial
site / Regenerate complete site / Remove partial site** decisions. Restored bases
are added to insert PCR tails. Origin-crossing or external-cut enzyme geometry
requires an explicitly prepared linear backbone.

For each fragment choose its source, range and orientation, then choose **Use as
a template for PCR** or clear it to use already prepared DNA directly. Fragment
sources support open/recent documents, file browse/drop and pasted DNA. The
Fragments menu changes count/order or imports several files together. Detect
Features is available for both the vector and donor snapshot; accepting proposed
donor features changes the copied donor, not the main vector document.

In Product, click **Choose Overlapping PCR Primers**. Set PCR target Tm and
annealing bounds plus minimum overlap length and Tm, optionally per junction.
The design chooses the shortest overlap meeting the targets within 15–60 bp;
direct/direct neighbours retain their longest compatible terminal overlap in
that range. Direct DNA never receives invented tails. Split allocation applies
where both neighbours use PCR. Each PCR product is reconstructed from the
literal ordered primers, then all adjacent overlaps and circular closure are
verified before a product is offered.

Review the prepared-DNA table and clickable diagram. **Inspect Prepared DNA**
shows the actual PCR/direct input with its primers. The existing Product Sequence
view, translations and Previous/Next junction controls review fusion boundaries.
Name primers in Fragment or edit their names in Product. Export FASTA or use
**Copy All Primer Data** for complete tab-separated order data.

After design, preview-only primer overlays appear on the donor template and on
the vector when vector PCR is chosen. Their binding coordinates are mapped back
to the original source, including reversed/wrapped donor selections. Sequence
inspection shows the non-binding tails using the existing primer display.
Generated names populate the Fragment fields; original source primer records
are retained unchanged until an explicit Add Primers action is chosen.

Circular or linear products are available in vector-free mode, including
single-fragment circularization by PCR or pre-existing overlaps. Assemble opens
an independent unsaved construct. History records restorable source → PCR/direct
preparation → assembly steps; PCR snapshots retain the ordered oligos. Alternating
red/blue history colours identify retained insert DNA in native files and the
product preview map. Save the new document separately.

Tm uses this application's existing reaction defaults, not SnapGene's proprietary
duplex model. These are exact-sequence simulations; exonuclease/polishing kinetics,
yield and experimental success are not predicted. Limits are 200,000 total input
bases, ten inserts/free fragments, unambiguous DNA, fragments at least 40 bp and
15–60 bp overlaps. See GIBSON_WORKFLOW_AUDIT.md for the component checklist and
unverified compatibility boundaries.

## In-Fusion and NEBuilder HiFi

Choose an opening/replacement region in a circular vector, or choose **Use current
linear vector (full length)** for a prepared linear backbone. Add and order 1–10
insert templates in Fragment. Reverse complements and source regions remain
available. Complete donor annotations are transferred within the supported model.

**Exact junction overlaps** is the new default. The overlap setting is the entire
shared region, not a tail on each primer. Optional comma-separated individual
overlaps supply one length per junction: two inserts require three lengths.

- **Opened vector / Downstream tails:** retain the vector; add homology to insert
  primers. At the closing vector boundary, the insert receives the vector sequence.
- **PCR amplify vector / Downstream tails:** design vector and insert primers;
  each downstream fragment receives the upstream terminal sequence.
- **PCR amplify vector / Split across primers:** divide each junction length
  between its two neighboring primer tails; odd lengths assign the extra base to
  the upstream reverse-primer tail. Split overlaps require vector PCR.

The target annealing Tm and minimum/maximum annealing lengths are configurable.
The product includes each selected template once; existing template homology is
not silently removed. Every prepared fragment is reconstructed from its primer
tails, and exact junction matching must reproduce the intended circular product.
Review primer sequences, Tm warnings and the junction table before exporting.

In-Fusion retains an explicitly labeled **Legacy tails on both insert
primers** option. It uses the older convention: internal junctions combine two
tails. The NEBuilder tool has its own method identity, primer report and guideline
warnings, using the same independently checked exact-homology sequence engine;
its enzyme-specific kinetics and end processing are not simulated.

The planner accepts 15–60 bp overlaps, but acceptance does not imply a method
recommendation. In-Fusion warns above 21 bp; NEBuilder warns above 30 bp and flags
short inserts and short overlaps in complex assemblies. The cited manufacturers'
recommendations are context-specific. Total template input is limited to 200 kb.
Restriction opening uses top-strand cut coordinates; staggered-end polishing and
resection are not modeled. Review these boundaries against the actual preparation.

## Golden Gate

Choose BsaI, BsmBI, BbsI or SapI and circular or linear assembly.

- **Prepared Type IIS fragments:** load DNA already carrying inward-facing sites.
- **Design PCR primers from templates:** enter unambiguous templates of at least
  40 bp and choose left/right fusion overhangs (3 bases for SapI, 4 for the others).

**Fill overhangs** supplies unique, non-palindromic sequences without
reverse-complement duplicates; it is a sequence heuristic, not an empirical
optimization. You can edit every overhang. Adjacent ends must match. Automatic
ordering handles a unique linear path or a circular chain beginning with the first
input. Internal Type IIS sites or additional sites created by primer preparation
are rejected rather than silently altered. Up to 30 PCR templates and 200 kb total
are supported in the design tool.

By default, fusion bases are added to templates, with one copy of each retained
in the product. **Reuse terminal template bases** instead requires the specified
overhangs to match the template ends exactly. Review the resulting product bases;
these two modes can produce different constructs. Primer design uses a four-base
GCGC clamp, enzyme-specific spacer, 60 °C annealing target and 18–30 nt annealing
segments. Primers and their annealing Tm are shown and can be exported as FASTA.

### Measured ligation assessment

**Load measured ligation data** accepts a local JSON count matrix. No empirical
matrix is bundled, no network upload is performed, and no percentage is invented
when data is absent or incomplete. A matrix must contain these fields:

```json
{
  "schema": "gge-ligation-counts-v1",
  "source": "Publication DOI, table/sample identifier and data provenance",
  "conditions": "Ligase, temperature, time and other relevant conditions",
  "counts": {"AATG": {"CATT": 90, "AATG": 0}}
}
```

The numeric example above is **synthetic schema illustration**, not measured
data and not a complete usable matrix. Each row/column identifies a physical
5′→3′ overhang. Include explicit measurements (including explicit zeros) for
every queried overhang and its reverse complement. Missing cells are not zero.
Count matrices are limited to 8 MB, 256 rows and 256 columns per row.

For each intended junction, the app calculates correct complementary ligations
divided by all ligations among the supplied reaction ends, separately in both
directions. It takes the lower directional ratio, then multiplies across unique
junctions. Free outer ends of a linear product are excluded. The report retains
source, conditions and formula. Self-complementary or reverse-complement-duplicate
junctions do not receive a numeric estimate. This conditional model assumes equal
end abundance and independent junctions; it is not SnapGene's exact calculation,
an efficiency prediction, or proof that the user's source data is experimental.

## Restriction cloning

Choose vector and donor enzymes, then **List compatible fragments** on Product.
Select the backbone, donor fragment and orientation explicitly. Each choice
shows lengths and zero-based top-strand cut boundaries. Natural source ends are
excluded because their preparation is unspecified. Preview verifies both modeled
junctions; choosing two enzymes alone does not establish directionality.

Reverse insertion exchanges the staggered termini as well as the sequence;
five-prime, three-prime and blunt-end inversions are regression-checked against
redigestion of the reverse-complemented source. The product begins with the chosen
backbone. Fully retained vector annotations are remapped; disrupted annotations
are omitted and donor annotation transfer remains limited by this workflow. Limits: 200 kb per
source and 20,000 candidate fragment pairs. Fresh restriction cuts declare 5′
phosphates. Supported whole-molecule methylation declarations are checked by the
digest engine; position-specific methylation and complete reaction chemistry
remain outside this model.

## Gateway BP/LR

Open an annotated circular recipient and load an annotated donor/entry document
from a file or open document. Pasted bases alone do not establish attachment sites.

- **BP:** vector attP1/attP2 plus donor attB1/attB2 creates attL1/attL2.
- **LR:** vector attR1/attR2 plus entry attL1/attL2 creates attB1/attB2.

Feature names must identify exactly one of each required site. Site 1 must be
forward, site 2 reverse, contiguous and in that order without crossing the origin.
The canonical top-strand crossover cores are GTACAAA and CTTGTAC; each annotated
site must contain exactly one expected core. Family identity comes from the user's
annotation, not the seven-base core. Review whether those annotations cover full,
functional attachment sites. Total source length is limited to 200 kb.

The preview exchanges DNA at matched core boundaries, creates hybrid attachment
features and preserves fully retained source features. BP hybrid site sequences
and a BP-to-LR transfer are checked against published canonical site sequences.
A separate **Actions → MultiSite Gateway LR** proposal supports 2–4 annotated,
ordered entries with reviewed numbered-site/core declarations. It is a bounded
sequence proposal rather than an unrestricted kit model; see EXPANSION_GUIDE.md.
Alternative layouts, by-products, selection markers/host viability and
recombination chemistry are not modeled. Rotation can prepare a standard layout.

## TOPO

Open a **linear prepared vector core**, select Blunt, TA or Directional and confirm
that the vector is TOPO activated with the method's required ends. An arbitrary
linearized vector is not automatically activated. Sequence alone cannot verify
this preparation. Total vector-plus-insert core input is limited to 200 kb.

- **Blunt:** blunt insert, unblocked/unphosphorylated five-prime ends; choose
  forward or reverse orientation.
- **TA:** single three-prime A insert overhangs and corresponding T vector ends;
  input both double-stranded cores without those single-stranded tails. The
  modeled top-strand product is vector core + T + oriented insert core + A.
- **Directional:** blunt insert including a forward CACC extension at one end,
  with a compatible activated vector whose single-stranded GTGG end is excluded
  from the entered core; only the intended forward product is modeled.

Blocked/labelled or five-prime-phosphorylated inserts are rejected. Vector
annotations and complete supported donor features are retained, including a
supported reverse insertion. Kit-specific
repair, rare reverse products, vector activation and topoisomerase chemistry are
not simulated. Verify the actual vector map and junctions before using the plan.

## Golden Gate: staged scarless PCR workflow

Use **Actions → Golden Gate Assembly → Insert Fragment / Insert Multiple
Fragments / Assemble Multiple Fragments**. In insertion modes, choose the copied
vector source and insertion position or contiguous replacement region. A linear
backbone can be supplied explicitly. A vector without suitable existing sites is
PCR-prepared; a compatible existing Type IIS pair uses direct digestion.

Set the donor fragments in their intended order. In **Scarless PCR assembly**
mode (the default all-PCR path of **Design assembly from selected fragments**),
selecting a donor feature or sequence region defines the fragment without
discarding its full source map. The new product retains the selected DNA exactly.
Use **Choose PCR Primers** for annealing Tm/length and upstream recognition-site
bases. **Adjust Overhangs** moves each fusion window while preserving the product.
Impossible or ambiguous non-complementary overhang sets are rejected.

Review the Product map/sequence and junction list. The component table and
clickable schematic open **PCR Product** and **Digested Fragment** inspection.
Primer overlays on source sequences show raised additions and matching binding
bases. Edit primer names in the Product table; Copy All Primer Data retains full
ordered oligos. Assemble creates an independent document with restorable
source/PCR/digest history and history colors.

**Golden Gate Settings** chooses a persistent enzyme list and default from 43
supported catalogue geometries. The nine starting choices are application
defaults; reaction conditions and enzyme efficiency must be checked separately.

Compatible circular vectors can instead be digested directly using their one
forward/one reverse Type IIS site pair. Only donors receive PCR primers; the
original circular vector and actual digest appear in inspection/history. Vector
fusion overhangs are fixed. Source selection from the main sequence and single
circular-origin donor arcs are supported. To mix existing inward-facing donor fragments with PCR templates, set each row
using **Prepare this fragment** (see below). Repeated vector-site choices remain
incomplete. No empirical optimization is claimed; measured-count
assessment requires a complete, identified user dataset. See the
[full component audit](GOLDEN_GATE_WORKFLOW_AUDIT.md).

## Shared In-Fusion and NEBuilder preparation

Their Vector / Fragment(s) / Product stages now provide the same source, primer
overlay, intermediate inspection and fusion-review controls as Gibson. In-Fusion
uses specified overlap lengths. NEBuilder offers a separate minimum overlap Tm
and vector-free circular/linear assembly. Optional fragment 5′/3′ additions are
included in ordered PCR tails and the product, while the original template stays
unchanged. Each method retains its own report/history identity. See the
[homology component audit](HOMOLOGY_WORKFLOW_AUDIT.md) for limits; single-stranded
oligo insertion is available within the bounded direct-oligo workflow below.


## Mixed Golden Gate preparation

1. Open a vector, then choose **Actions → Golden Gate Assembly → Insert Multiple
   Fragments**. Choose the Type IIS enzyme. An appropriate existing vector pair
   uses direct digestion automatically; otherwise choose the vector PCR region.
2. In Fragments, load and order the donor sources. Use **Design assembly from
   selected fragments** for this workflow. Select each row and set **Prepare this
   fragment** to **Run PCR and digest** or **Digest existing Type IIS sites**.
3. For PCR, select the intended feature/sequence range. For direct digestion,
   existing sites define the fragment; clicking the map inspects the full source.
   Imported sources with appropriate existing sites can be recognized directly.
4. Preview Product. Existing physical ends are fixed; **Adjust Overhangs** allows
   changes only where PCR preparation can supply both ends. PCR templates remain
   intact and added fusion bases occur once. Mixed preparation does not promise a
   scarless concatenation: inspect every junction in Product Sequence.
5. **Inspect Prepared DNA** shows the actual input/PCR molecule and digest. Only
   PCR components receive designed primers. An all-direct product hides empty PCR
   controls. Full primer tails remain in copy/export, while source overlays place
   nonmatching tails above the annealed region.
6. Assemble and save the independent product. History contains source, PCR where
   actually used, digest and assembly snapshots. It does not invent a vector PCR
   or donor PCR for a directly digested source.

Compatible ends do not establish experimental yield. Internal or reconstructed
recognition sites, incompatible ends, supported methylation blocks and ambiguous
DNA fail explicitly. The generated examples/cloning-review folder contains a reproducible 402 bp
mixed assembly, source files and a saved expected product for software review.
The broader legacy manual-overhang modes remain available;
see the [Golden Gate audit](GOLDEN_GATE_WORKFLOW_AUDIT.md) for bounds.

## NEBuilder direct single-stranded insert

Load one **single-stranded** 31–200-base oligo into Fragment and supply an explicitly
prepared full-length linear double-stranded vector. Use the oligo directly; its
5′/3′ terminal homology must match the two vector ends exactly within 15–60 bases,
with a nonempty intervening payload. Choose the oligo orientation deliberately:
the ordered 5′→3′ strand remains separate from its assembly orientation.

Preview Product, inspect the actual ordered oligo and copy it using **Copy Ordered
Oligo**. The modeled product retains the backbone and payload once, with each
homology arm consumed once. Direct-only preparation has no invented PCR primers.
Known single-strand declarations survive selection and are rejected by the older
TOPO, TA/GC and Gateway double-stranded-core planners.
SnapGene/GenBank single-strand declarations are preserved; a known single strand
is drawn without a fictitious complement. This workflow does not design vector
PCR in the same operation. See the [single-strand audit](SINGLE_STRAND_WORKFLOW_AUDIT.md).

## Method references

- [Takara: In-Fusion terminal overlaps](https://help.takarabio.com/36168/kb/article/110096/how-does-infusion-cloning-work)
- [Takara: splitting overlaps requires vector PCR](https://help.takarabio.com/36168/kb/article/109861/can-i-split-the-homologous-15nt-overlap-between-the-insert-and-vector-or-adjacent-inserts)
- [NEB: NEBuilder HiFi guidelines](https://www.neb.com/en/tools-and-resources/usage-guidelines/guidelines-for-using-nebuilder-hifi-dna-assembly)
- [NEB: ligase-fidelity data interpretation](https://tools.neb.com/~potapov/ligase-fidelity-viewer/help.html)
- [Potapov et al. 2018: measured four-base overhang ligation](https://doi.org/10.1021/acssynbio.8b00333)
- [Thermo Fisher: Gateway canonical crossover sequences](https://www.thermofisher.com/order/catalog/product/12535029/faqs)
- [Thermo Fisher: Gateway technology manual](https://documents.thermofisher.com/TFS-Assets/LSG/manuals/gatewayman.pdf)
- [Thermo Fisher: TOPO end requirements](https://www.thermofisher.com/us/en/home/technical-resources/technical-reference-library/cloning-technical-support-center/pcr-cloning/pcr-cloning-getting-started.html)


## Fragment primers — preview.71

The Gibson Fragment page puts **Primer 1** and **Primer 2** immediately below
the annotated preview. Choose a saved primer by name or type its complete
5′–3′ sequence. Each row also has **5′ Phosphorylated** and **Reverse
Complement** controls. The right side contains the source, PCR/direct choice,
blunt-end polymerase model, amplified region/size, orientation and status.
Browse and Paste DNA are in the source dropdown. Multiple-fragment workflows
retain a compact fragment selector and add/remove/order controls.

Two entered primers define a literal PCR product against the full source.
Matching requires at least 12 exact 3′ bases; unmatched 5′ tails are retained.
When several inward-facing site pairs are possible, choose the amplified
product explicitly. PCR evidence, retained features and declared phosphorylation
follow the prepared DNA into assembly; it is not amplified a second time.
Orientation controls change placement of the prepared product. Empty sequence
fields retain automatic design through Product → Choose Overlapping PCR Primers;
the resulting sequences are displayed in these same rows. Editing one converts
the pair into explicit oligos. A single entered primer blocks assembly.

Map, Sequence, Enzymes, Features and Primers remain linked to the copied source.
The Enzymes tab lists common restriction sites; double-click a site to select it.
The lower-right product name and assembly controls stay beside the status panel.

## Vector PCR from supplied primers

In preview.72, the Gibson **Vector** page has inline **Primer 1** and **Primer 2**
rows beneath the annotated preview, matching the Fragment layout. Select
**Linearize by PCR**, then choose saved primers or enter both complete 5′–3′
sequences. The amplified source range and product size appear on the right.
Repeated binding sites require an explicit PCR-product choice. Each row includes
phosphorylation and reverse-complement controls. Source DNA remains unchanged;
the reviewed PCR product is the vector used for assembly, including its tails,
without a second round of automatically designed vector tails.

Choose **Linearize with restriction enzymes** for the two Cut/enzyme rows and
site-of-insertion list. Enzymes with multiple cuts require an exact site choice;
map clicks on the chosen enzyme's cuts retain restriction mode. Vector orientation
arrows apply to either prepared product. **Use directly as the linearized Vector**
is available for a linear source. In restriction/direct modes the primer rows are
disabled and their contents remain available when returning to PCR. The Vector
and Fragment pages share product-name, Cancel and Assemble controls at lower right.

The separate PCR dialog described below remains an internal compatibility path;
the primary Gibson workflow now uses the inline controls above.

In the Gibson Vector tab, choose **Amplify Vector with Primers…**. Select saved
primers or paste exact forward/reverse oligos in the PCR window. Run PCR and
review the product and binding-site pair; repeated sites require an explicit
choice. **Use PCR Product as Vector** returns the selected linear molecule to
Gibson. Existing primer tails and PCR evidence are retained; the vector becomes
a directly prepared fragment, so another set of vector PCR tails is not added.
The original vector document is unchanged. Cancel leaves the assembly inputs
unchanged. Insert preparation is chosen independently: already primer-tailed
insert PCR products should be used directly. This workflow is an independent
implementation. The supplied Jacob Dums tutorial narration was reviewed: select
the replacement region in Vector, linearize by PCR, choose the insert region and
orientation, then design overlapping primers under Product. The Vector tab now
exposes **Vector preparation → Linearize by PCR** for
that path. **Amplify Vector with Primers…** is the separate path for saved or
custom literal primers.
