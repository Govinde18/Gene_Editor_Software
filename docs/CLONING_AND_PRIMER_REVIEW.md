# Cloning and primer review

Open **Launch Govinde Gene Editor.bat** in the application folder. The launcher
uses the latest verified build. Older executables inside archived `dist` folders
keep their older interface.

## Review a vector or fragment

1. Open a sequence and choose the cloning method.
2. Use the workflow's Vector or Fragment view to review that source. Map,
   Sequence, Features and Primers stay together inside the workflow.
3. Use **Detect Features…** where available to review common-feature matches.
   Review the proposed annotations before accepting them.
4. In Features or Primers, use Find to narrow the displayed records. Click a
   disclosure arrow beside a name to open its inline details.
5. Use **Inspect Feature** or **Inspect Primer**, or press Enter in the list,
   for complete read-only inspection. Arrow keys move between visible records
   and follow their positions on the map.

**Options → Expand All / Collapse All** changes all disclosures. Alt-clicking a
disclosure arrow performs the same expand/collapse operation for the list.
Selecting a feature on the map reveals its corresponding feature record, even
when the previous Find query hid it.

The cloning annotation lists are read-only. Make annotation edits in the main
document. After changing source content, review the refreshed source and create
a new product preview before assembly.

## Copy a primer without losing its tail

Select its record, then choose **Copy Primer** or press Ctrl+C while the cloning
primer list has focus. This copies the complete ordered sequence, including its
5′ tail. Selecting an expanded detail child still targets its parent primer.
Identical names do not combine separate primer records.

Inline primer details show up to 300 bases. Copy retains the complete sequence.
Use Inspect Primer for binding details. The Options menu can also reveal the
ordered-sequence column.

**Full oligo Tm** is calculated for the complete ordered sequence using this
application's reaction defaults. It is distinct from an imported binding-site
temperature. Browsing preserves saved temperatures. Ambiguous sequences or
analyses beyond the calculation limit show an unavailable result. These values
do not reproduce SnapGene's optimal primer–template duplex model.

## Select records and control their appearance

In the main Features and Primers views, selection checkboxes choose records for
actions. The separate eye column controls their visibility on maps and sequence
tracks. Visibility changes support Undo. Space or Enter in the eye column also
toggles visibility.

Primer Actions can set or reset colours for selected records in one Undo step.
Checked records remain selected when a Find query hides them; the count helps
you see the scope of an action. Use **Clear Selection** in Features or
**Clear All Primer Checks** in Primers to clear those checks.

Native GGE projects retain primer display preferences. When saving DNA files,
keep the matching `.primers.json` companion file if you want this application's
primer colour and visibility preferences restored. Changed primary files do
not receive stale companion preferences. This is an application round-trip
mechanism, not native SnapGene primer-colour export.

## Display and review limits

Light and dark themes share the same controls. Reduce Motion avoids disclosure
animations. Expanded details remain prepared when scrolling or changing tabs.
Long feature summaries and primer calculations have documented bounds; full
source annotations are retained. See `PRESENTATION_GUIDE.md` for those bounds.

These views help review sequence-based cloning plans. Simulated products and
automated checks do not establish experimental cloning success. Full SnapGene
functionality and identical interaction timing remain outside the verified
scope of this update.
