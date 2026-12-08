# Navigation and display controls

## Sequence workspace — preview.73

The default sequence layout uses continuous bases across the available width,
with a persistent coordinate ruler, 5′/3′ strand labels and a base count at the
right of each DNA row. **Display → Group Bases in Tens** restores the spaced
format. Grouping and Find visibility are retained in document display preferences.

Find is hidden until **Ctrl+F** or the lower-left magnifier is used; **Esc** in
the search field closes it. **Ctrl+G** focuses the position field. These commands
also stay inside the active cloning preview, including detached cloning windows.

Click **Select…** or the selection readout to enter inclusive base positions.
Circular documents accept ranges crossing the origin, for example `590–20`.
The readout includes selected length and GC content (explicitly labelled when
ambiguous bases are excluded). A visible read-mode caret and held-edge drag
scrolling help with selection without entering edit mode. Feature and amino-acid
clicks retain their existing DNA/codon selection and inspection behavior.

Primer rows reserve only the space they need: fully paired primers use one
sequence row, mismatches have a separate raised row, and unpaired tails retain
their own raised display. Enzyme labels remain above the actual primer lanes.
Protein-coding translation bands use their feature color with readable text in
both themes. All of these controls change presentation or selection; biological
edits still use the explicit editing controls and undo history.

The main status line shows the active document's selected base ranges and exact
selected DNA length, including selections across the circular origin. Long lists
of separate segments use a bounded summary; the total still counts every selected
range. Selection updates from an inactive document do not replace the current
document's status.

Map feature selection keeps the map visible. A double-click opens the feature
editor; cancelling leaves the source unchanged. Drag on the DNA backbone or a
feature to select DNA. Circular selections can cross the origin in either
direction. Drag the background, Alt-drag or middle-button drag to pan instead.
Shift-clicking features extends the selected span; on a circular map this uses
the shortest covering arc. Supported cloning input coordinates receive the finished
range at mouse release, while linked sequence inspection follows the live selection.
Origin-crossing vector replacement still requires a prepared backbone, as described
in the cloning workflow guide; selecting a wrapped map range does not add support
for an unsupported reaction preparation. A source
change cancels an in-progress gesture.

Auxiliary dialogs and document windows owned by the editor are fitted to the
available desktop area on first display. Later manual resizing remains yours;
native file dialogs and unrelated windows are excluded.

Preview.69 adds independently implemented controls based on observed and
documented SnapGene behavior. The launcher changes only after the candidate
passes validation. These are display operations; they do not rewrite biological
sequence records or experimental history.

Use the **Split Window** button at the left of the Map/Sequence navigation strip,
or **Ctrl+/**. Its arrow offers **Top–Bottom** and **Side-by-Side**. Each arrangement
remembers its own divider proportions. The two panes share selected DNA and keep
their own display controls. This implementation pairs Map and Sequence; it does
not yet support every arbitrary pair of SnapGene view types.

In Sequence view, **Wrap to Window** fits the line width to the available space.
The neighboring fixed-width button toggles a remembered width; its arrow offers
presets and **Custom Width…** from 10 to 1,000 bases. Ctrl+Up/Down adjusts the
current width by one base and updates the visible controls. Use the horizontal
scrollbar, a horizontal trackpad gesture or Shift+wheel for a line wider than
the window. Unlimited unwrapped lines are not implemented.

**View → Font Size**, also available under a sequence preview's **Display** menu,
offers Smallest through Biggest, plus exact sizes from 8 to 24 points.
**Ctrl+= / Ctrl++** increases, **Ctrl+−** decreases and **Ctrl+0** restores Normal
(12 pt). Ctrl+wheel changes sequence lettering. Translation symbols and their
selectable codons scale with the DNA. The focused view receives zoom commands;
click the map or sequence pane first when using a split layout. Read-only
sequence and map previews handle their own zoom shortcuts. Ordinary interface
labels keep their UI font for compact navigation.

The minimap shows forward/reverse feature lanes, bound primers, the caret,
selected DNA and the visible region. A click moves the caret, preserving the
established click behavior. Drag the viewport to browse while retaining the
caret and selected DNA. With the minimap focused, arrow/Page keys and Home/End
browse the document. Hover previews show the exact target base, a 60-base DNA
block and annotations at that base. **Display → Show Sequence Preview on Minimap
Hover** disables this optional preview. Joined features are tested against their
actual parts, so an intervening gap is not reported as part of the feature.

Map wheel zoom preserves the DNA point beneath the pointer, supports partial
wheel gestures and does not zoom on a purely horizontal wheel event. Starting
a drag stops the previous zoom animation. A newer navigation hint replaces an
older hint rather than being erased by its old timer. **View → Reduce Motion**
finishes navigation immediately and removes animated hints and disclosures.
Timing values are independent implementation choices, not measured SnapGene
timings.

When map labels do not fit, click **labels hidden · Details…** at the bottom right.
**View → Map Details…** inside the map's View menu is also available without an
overflow. The read-only list includes enabled visible features, bound primers
and selected enzyme-cut groups. Filter by words or annotation type and sort the
columns. Locations retain compound parts and circular-origin segments. **Go to
Annotation** selects the true ranges in Sequence view, or navigates to a cut.
Source/annotation/enzyme/display changes invalidate navigation from an old list;
close it and reopen the current map details.

Display preferences retain font size, custom width, split arrangement and hover
preview choice through the application's native/recovery view state. Older
documents retain the default 12 pt lettering and top-bottom split. Theme changes
recolor existing restriction/primer/history/feature records and preserve their
selection, expanded details and reading context. Requesting an already active
theme does not rebuild those records. A fresh/restored normal window is bounded
to the available work area on supported desktop sizes.

Cloning previews retain their reading position and caret when colors or display
annotations refresh on the same input DNA. A protein selection is rebound only
when its exact amino-acid/codon records still match. A selected primer is restored
without repeating its reveal animation. Selecting another source, changing the
DNA or explicitly navigating to a new map target still updates the preview;
inspection state is not carried blindly between inputs.

Cached sequence line images are bounded to 8 MB each, with a 64 MB cache budget
per view. Oversized wide/high-DPI lines paint directly into the visible area
instead of allocating a full-line bitmap. This limits display-cache memory;
sequence models, annotations and other application data have separate costs.

Reference behavior was checked against the installed basic SnapGene application
and these official pages: [split windows](https://support.snapgene.com/hc/en-us/articles/10383851677972-View-a-Sequence-with-a-Split-Window),
[sequence line width](https://support.snapgene.com/hc/en-us/articles/10383735425556-Adjust-the-Line-Width-in-Sequence-View),
[font size](https://support.snapgene.com/hc/en-us/articles/10383700880916-Set-the-Default-Font-Size-for-New-Files),
[minimap hover preferences](https://support.snapgene.com/hc/en-us/articles/55326535686804-Show-or-Hide-the-Sequence-Preview-on-Minimap-Hover)
and [Map/Sequence view changes](https://support.snapgene.com/hc/en-us/articles/34768892944916-Changes-to-Map-and-Sequence-Views-in-SnapGene-8-0).
Sequence Focus now has its own controls: View → Focus Sequence on Region
(Ctrl+Alt+Z or Ctrl+Alt+=), or the lower-left magnifier with a plus sign.
Opening it uses the current DNA selection. From/to positions are one-based and
inclusive; original document coordinates are retained. Circular ranges crossing
the origin display both ends in increasing reference order, with the middle
hidden. Changing focus preserves existing DNA selections. New drags select only
visible bases, and multi-part selections cannot silently delete the hidden gap.
Close the controls to restore the full sequence; going to an outside position
or entering direct Edit mode also restores it. Native/recovery workspace saves
retain focus context. Map focus, draggable handles and focus filtering of all
annotation tables remain separate unfinished work.

In viewing mode, typing a DNA base, pasting or deleting bases opens a compact
review window. Edit → Insert / Replace Bases (Ctrl+I) also opens it. It accepts
plain DNA and one FASTA/GenBank record, reverse complement and a chosen number
of N bases. Pasted features, bound primers and DNA colors can be transferred;
unbound primers have no source interval and are omitted. Cancel leaves the
document unchanged, and Apply is a single undo step. F2 retains direct editing.
Annotation Delete continues to remove the annotation before its DNA.

References: [Focus on Region](https://support.snapgene.com/hc/en-us/articles/10384039074324-Focus-on-Region-aka-Zoom)
and [reviewed DNA editing](https://support.snapgene.com/hc/en-us/articles/10384308572180-Edit-a-DNA-or-RNA-sequence).

Print / Page Layout takes a snapshot of the sequence and pre-fills a contiguous
selected region when available. Multi-region selections require choosing one
continuous range explicitly. Preview shows the configured paper, orientation,
coordinates and sequence layout before output. Sequence layouts provide
searchable text; current-view figures retain their screen theme and may include
cached image content. Printing from a focused cloning preview uses that visible
construct rather than the hidden main document.
