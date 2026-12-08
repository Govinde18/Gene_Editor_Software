# Agarose gel simulation

Open the **Gel** document tab. **Gel Simulation** shows a source-aware workspace;
**Digest Comparison** retains the batch enzyme comparison tool.

1. Click a numbered lane or its row, then choose an open DNA document. **Add DNA**
   imports a source without changing the original document.
2. Choose **cut with**, **amplified by PCR**, **uncut**, **Plasmid isolation**, or manual fragment sizes.
   Choosing a circular DNA source without active cutters now shows a supercoiled
   band immediately after calculation. **Plasmid isolation** shows supercoiled,
   linear and nicked/open-circular forms; **Plasmid Forms** can enable a supercoiled
   dimer and adjust the illustrative spacing/brightness. This is a display of
   possible forms, not a prediction of which forms an isolation will produce.
3. For digestion, select up to four enzymes. The Map/Enzymes previews show common
   sites and selected cutters; the editable selectors contain the full catalogue.
   Click an enzyme to select it; Shift-click adds cutters up to the four-enzyme limit.
4. For PCR, choose saved primers below the preview, click their map labels or
   primer-table rows, or paste complete ordered sequences. The product model uses
   at least 12 matching 3′ bases and retains each 5′ tail once. Multiple supported
   products are all listed; their yields and relative amplification are not predicted.
5. Click bands or fragment rows to highlight their source regions. Equal-size
   products co-migrate but remain separate in the list. Use Duplicate, Clear and
   the arrows to arrange lanes. The lane count includes MW (up to 26 sample lanes).

The agarose control changes actual migration distances. The vertical slider beside
the gel changes run time; move down for a longer run. Gel Properties contains field
strength, buffer, usable gel length and measured standards. Changing the ladder
does not rescale sample migration. Products beyond the usable length are reported
and not drawn. Dense ladder labels use leader lines to preserve actual positions.

Save Gel writes a version-2 `.ggegel` containing lane settings, conditions, ladder,
optional calibration and bounded annotated source snapshots. It excludes original
import archives. Reopening recalculates products, so saved results cannot override
changed preparation settings. Legacy version-1 manual gels remain readable.
Saving the DNA document alone does **not** save the gel workspace. Gel settings
currently require an explicit Save Gel; automatic session recovery is not provided.

Right-click the gel to copy its image or fragment list and toggle inverted display.
Export supports PNG, SVG and PDF through the existing figure export controls.

## Migration model and limits

Default distances use the vWBR reciprocal mobility formula, reproduced as equations
3.1–3.2 in [Joyeux and Buyukdagli, 2009](https://arxiv.org/abs/0908.0230):

`1/μ = 1/μL + (1/μS − 1/μL) exp(−N/m)`

`μL = 1.99 × 10⁻⁴ exp(−1.59 C)`;
`μS = (3.56 − 0.58 C) × 10⁻⁴`; `m = 7490 + 2780 C`.

Here N is bp, C is numerical agarose percent and mobility is cm²/(V s).
Distance in mm is `10 μ E t`, with E in V/cm and t in seconds. These are published
condition-specific empirical coefficients, **not** a fit to SnapGene or to the
user's apparatus. The cited vWBR experiments covered approximately 200–48,502 bp,
0.5–1.3% agarose and 0.71–5 V/cm; wider settings are explicitly estimates outside
that range. Buffer is recorded without an invented universal correction. Band
brightness and broadening are illustrative; the tool does not predict staining,
loading, heating, partial digestion, PCR efficiency or experimental success.

Measured standards take precedence, lock agarose/run-time controls to their
recorded conditions, interpolate distance against log10(bp) and never extrapolate
outside the measured sizes. At least three monotonic standards are required.
Uncut circular DNA is drawn as an **illustrative supercoiled form**. In Plasmid
isolation, each monomer retains the same true bp count and a dimer has twice that
count. A linear ladder cannot directly size circular conformers by their position.
The three default forms are separately selectable even though their bp counts match.

The usual qualitative ordering is supported by
[NEB's plasmid band guide](https://www.neb.com/en-gb/faqs/what-are-the-additional-bands-i-see-on-the-gel):
supercoiled is typically faster than linear and nicked/open circular slower.
[NEB's ladder notes](https://www.neb.com/products/n0472-supercoiled-dna-ladder)
also describe variation with buffer, agarose and electrophoresis conditions.
No universal quantitative ratios can be inferred from these descriptions.

Our defaults (supercoiled 1.35×, linear 1×, open circular 0.60×; optional supercoiled
dimer 1.35× the mobility of linear DNA of the dimer's true length) are **editable
illustration choices**, not NEB measurements, published fitted coefficients, or a
calibration to SnapGene. Relative brightness defaults are also illustrative and
do not predict yield, purity or preparation fractions. Field/time and agarose
adjust the underlying linear reference; the ratios do not model changes in
superhelicity, intercalating dye or condition-dependent changes of band ordering.
If a measured linear reference is loaded, multiplying its distance by a display
ratio still gives an illustrative circular-form position, not a measured circular
prediction. The gel footer, lane note and exported fragment list identify these
forms explicitly. Quantitative topology-specific calibration remains outstanding.

## Interface references

The layout and interactions were compared with the supplied screenshots,
[official tutorial](https://www.youtube.com/watch?v=5icVULeBa7c),
[second tutorial](https://www.youtube.com/watch?v=8xy2IXMnxok),
[gel creation guide](https://support.snapgene.com/hc/en-us/articles/10384180657684-Create-an-Agarose-Gel)
and [PCR gel guide](https://support.snapgene.com/hc/en-us/articles/10384218428180-Simulate-a-PCR-Product-on-an-Agarose-Gel).
This is an independent implementation; it does not claim identical proprietary
migration calculations or complete SnapGene feature parity.
