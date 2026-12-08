# Golden Gate workflow: implementation and remaining differences

Reference: SnapGene's official illustrated guides for [pre-existing Type IIS sites](https://support.snapgene.com/hc/en-us/articles/10384162257684-Golden-Gate-Cloning-of-Multiple-Fragments-into-a-Vector-with-Type-IIS-Sites), [vectors without sites](https://support.snapgene.com/hc/en-us/articles/10384177073300-Golden-Gate-Cloning-of-Multiple-Fragments-into-a-Vector-with-no-Type-IIS-sites) and [enzyme settings](https://support.snapgene.com/hc/en-us/articles/10384145896084-Set-the-Enzymes-for-Golden-Gate-Assembly).
The installed Viewer locks cloning simulations; hidden licensed controls have not been inspected.

## Implemented in the new candidate

- Actions → Golden Gate Assembly offers single/multiple insertion, fragment assembly and enzyme settings.
- Vector insertion uses Vector / Fragments / Product stages with annotated maps, sequence, features and primers. Sources are copied; experimental files are not edited.
- PCR-vector opening by insertion position, contiguous replacement or an explicitly prepared linear backbone; source orientation and surviving original origin are preserved.
- Compatible circular vectors are automatically digested directly when the selected enzyme has exactly one forward and one reverse site. The retained enzyme-free arc is verified against original source coordinates; the input vector remains a real circular source in inspection/history. No vector PCR or vector primers are invented.
- Scarless PCR mode retains the intended selected DNA exactly. Donor feature/sequence selection can define a region, including a single circular-origin arc. Complete source snapshots are retained in history.
- Adjustable three/four-base junction windows, with unique non-complementary overhang constraints. Moving a window changes primers and prepared fragments without changing product DNA.
- Direct-vector junction windows are fixed by its physical cut overhangs; internal PCR/PCR junctions remain adjustable. Maps and diagrams use consistent insert-history colors, leaving the backbone neutral.
- Explicit primer annealing target/bounds and 2–9 upstream A/C/G/T bases; names can be edited and complete oligos copied/exported.
- Source primer overlays display binding regions and raised tails without adding records to the source. Product primer records retain complete ordered sequences.
- Prepared-component table and clickable digest schematic; actual PCR and digested DNA can be inspected with Type IIS sites, annotations and primers.
- Sequence-backed fusion review, verified circular closure and linked restorable input → PCR → digestion → assembly history; alternating history colors.
- Persistent user-selected enzyme list/default, nine starting choices and 43 supported catalogue geometries. Catalogue membership describes a cut geometry, not recommended reaction conditions or supplier availability.
- Existing prepared-site/manual-overhang modes and externally supplied measured-count assessment remain available.

## Remaining differences and bounds

The insertion workflow supports direct vector digestion plus PCR-prepared donors, PCR preparation of all components, and mixed PCR/directly digested donors. A per-fragment preparation control retains its choice with the source through selection and reordering. Existing sites define fixed ends; PCR-to-PCR fusion ends may be reviewed separately. Mixed preparation uses literal end-based ligation: selected PCR template bases are retained, and added fusion bases remain once. It does not promise scarless concatenation. Actual source/PCR/digest inspection and history never invent a PCR step for a directly digested component. Product recognition sites recreated across fusions or the circular origin are rejected.

Loaded files reuse blank rows and appropriate existing sites are recognized as direct preparation. Import checks the 30-row limit before changing any input; an over-capacity request cannot overwrite the final row. Repeated vector Type IIS site choices, non-Type-IIS vector preparation, origin-crossing replacement selections and larger unrestricted assemblies remain incomplete.

Scarless design uses up to 30 components and 200,000 input bases; each selected component must contain at least 48 unambiguous bases. Constraint search stops after 100,000 states. A product containing a chosen enzyme site, including across a fusion/origin, is rejected. Unsupported translation coordinates remain explicit review/error states; interrupted annotations are not fabricated.

Automatic junction selection uses sequence constraints. It does not reproduce SnapGene's empirical overhang optimizer. Measured-data assessment is conditional on a complete user-supplied matrix with source/conditions; absent/incomplete data is reported unavailable. No bundled empirical dataset, full reaction chemistry, buffer compatibility, digestion efficiency, ligation yield or experimental success prediction is provided. Annealing Tm uses application defaults, not proprietary SnapGene calculations.

Exact licensed-control parity, proprietary graphics/font metrics and animation timings are not established. This checklist records implemented behavior and limits, not full SnapGene equivalence.
