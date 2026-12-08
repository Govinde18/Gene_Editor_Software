# Presentation controls

For Preview.69 split arrangements, lettering, visible wrap controls, map details,
minimap navigation and palette continuity, see [Navigation and display](NAVIGATION_AND_DISPLAY.md).

The shared interface uses original vector-style line graphics, compact neutral
controls, flat tabs and explicit UI/table typography in light and dark modes.
Sequence-entry and alignment text keep their explicitly requested monospace
fonts; the global UI styling does not replace them with proportional text.
Restriction labels use neutral ink; feature colors stored in documents remain
unchanged. High-DPI icons render at the requested physical resolution instead of
stretching a fixed-size bitmap. Document-tab close buttons use neutral SVGs.

Choose **View → Toolbars**, or right-click the main toolbar:

- **Icons and Text** places labels below their icons.
- **Icons Only** makes the toolbar shallower.
- **Text Only** retains the same commands with labels.
- **Use Small Size** chooses compact icons; clearing it uses larger icons.

These choices retain the same action objects and keyboard bindings. They persist
as application preferences rather than document metadata.

Map and Sequence display menus sit at the upper right of standalone and cloning
previews. Main documents reuse their existing top navigation strip, avoiding an
extra empty control row. All eight cloning workspaces use the same styles.

**View → Reduce Motion** disables eased map zoom, animated primer disclosures
and sequence navigation flashes. Enabling it during zoom immediately reaches the
requested zoom target. DNA/annotation selections stay intact. Normal map zoom
uses 140 ms easing; sequence location hints fade over 280 ms. View switching is
immediate. The UI avoids decorative page slides or blocking transition delays.

The reference was SnapGene's published [Map and Sequence layout guide](https://support.snapgene.com/hc/en-us/articles/34768892944916-Changes-to-Map-and-Sequence-Views-in-SnapGene-8-0)
and [toolbar customization guide](https://support.snapgene.com/hc/en-us/articles/10383818538004-Show-or-Hide-the-Toolbars).
This is independently drawn artwork and independently chosen timing. Exact
SnapGene icon pixels, animation frames, native title bars, all specialized
dialog layouts and complete functionality are not reproduced.

Primer duplex previews support click/drag and Shift selection, arrow/Home/End navigation, Ctrl+A and Ctrl+C. Copy includes selected primer bases in ordered 5′→3′ orientation, including raised extensions. Hover shows the primer index, match state and template coordinate (where present). These inspection controls never edit the primer or template; switching the displayed binding site clears selection and scroll position.

Designed cloning-primer reviews open on Primer Duplex when a validated prepared-template context is available. The raised tail and exact annealing segment are selectable, with a Copy Selected Bases button and selection count. The same selection controls appear in the live primer editor; switching sites clears the old selection. Reviews without template evidence retain their explicit details-only view. This literal planned-site display does not calculate energetically folded structures or establish specificity.

Cloning settings, the cloning method selector and the overlapping-primer options dialog accept wheel changes only while the field is focused. Click or Tab into a field to edit it with the wheel; keyboard and button edits retain their normal behavior. Over unfocused fields, wheel and trackpad events are forwarded to the surrounding settings/table scroll area. This prevents accidental overlap or method changes while browsing a prepared product.

Cloning preview Features can be filtered by name, type or displayed region. Features and Primers expose explicit Inspect buttons and table-local Enter inspection. Arrow/Home/End/Page navigation follows visible rows and highlights their DNA in the preview; programmatic selection for copying retains the map view. Changed source content or annotation identity invalidates a table action and requires fresh selection. Ctrl+4/Ctrl+5 within cloning focus the respective annotation table. Raw DNA and ordered oligos in the inspector use monospace text.

Feature selection, editing and deletion resolve the exact current annotation record, including fully identical duplicates. Stale copied records cannot act on a newer annotation. Feature visibility checkboxes now mark the document modified and participate in Undo/Redo. An edited feature remains selected using the actual newly installed record.

The main Features view uses expandable records with Feature, Location, Size, Color, Direction and Type columns, Find features and an Actions menu. Detail rows are lazy read-only text, including joined/origin locations, bounded DNA previews and coding translation symbols/stop counts from the existing translation engine. Explicit metadata review markers and unresolved reverse-origin coding order remain review states. Compact GC/translation work is limited to 250,000 feature bases and 10,000 joined segments; source records are retained. Details appear after native row animation settles to prevent transient overlap; Reduce Motion reveals details immediately. Native light/dark disclosure chevrons use original scalable artwork.
Feature record selection and visibility (preview.60): checkboxes select action
records without changing the document. The separate final eye column toggles a
record on the map and sequence tracks, with Undo. Space/Enter in that column also
toggle visibility. Hidden records remain in the list in gray. Actions apply to
checked records even when filtered out; their total remains visible in the count.
Select All Matching adds only current matches; Clear Selection clears all checks
and the highlighted row. With no checks, Actions use the highlighted row. Editing
is available for one target only. Batch visibility and deletion are single Undo
steps. Exact record identity prevents a stale equal annotation being substituted.



Preview.61 primer records: Find, Actions, record count, Details, PCR and Options share one toolbar. Options contains sorting, columns and Expand/Collapse All. Alt-click a disclosure to expand/collapse all records; original chevrons remain visible in light/dark themes. Select All Matching adds current matches while preserving earlier checks; Clear All removes checks including filtered rows. PCR pairing retains source order. Edit/Delete/Copy act on the highlighted row. Full oligo Tm is computed read-only from the complete ordered sequence using application reaction defaults; imported/saved binding-site temperatures and missing values remain untouched. Ambiguous bases and analyses above10,000 bases show unavailable; first300 bases are previewed in disclosures while Copy keeps the complete sequence. These calculations do not model SnapGene's optimal primer–template duplex. Cloning primer sequences are monospaced and Length headers have practical minimum widths.


Preview.62 primer controls: name/length/color/binding site/direction/full oligo Tm follow a familiar visual order. The separate final eye controls visibility; selection checkboxes retain PCR/action choices. Mouse and Space/Enter in the eye column work independently of selection. Features and Primers share scalable eye artwork with selected-row contrast in both themes. Actions sets/resets selected primer colors as one Undo step, including checked filtered-out records. Custom colors paint circular/linear maps, sequence tracks and PCR diagrams; mismatch/unpaired warnings keep their warning colors. Native GGE projects retain full primer display data. For DNA files, this app restores matching duplicate color/visibility preferences from its companion .primers.json file only when the saved primary file fingerprint matches; changed primary files do not receive stale display preferences. This is an app roundtrip mechanism, not SnapGene-native primer color export. A ready Gibson DNA plan remains ready after display-color changes.

Sequence toolbar background colors are explicitly repolished when a theme changes, including changes made before the first sequence view is shown. This prevents old dark backgrounds under light-theme text.


Preview.63 cloning review: Features/Primers use inline expandable records with familiar column order, Options Expand/Collapse All and Alt-click disclosure. Feature summaries reuse the main editor joined/origin/translation evidence. Primer details show ordered DNA and full oligo properties without rewriting saved temperatures; Copy retains the complete oligo and maps selected child details to the exact parent record. Length and binding-site sorting are numeric. Up/Down skips metadata children while following visible records on the map; Enter opens complete read-only inspection. Map feature selections reveal filtered records. Source refresh preserves live record expansion/selection, while stale disclosure refresh is deferred beyond the click. Expanded cards prepare their text even when hidden/offscreen; collapsed cards cancel pending reveal. Unchanged detail HTML preserves selected text. Source integrity checks cover all these operations. A generated100kb/200feature/50primer Windows workload measured load1242ms,filter25ms,ExpandAll810ms,scroll-last11ms; these are this-desktop measurements, not a SnapGene timing comparison.
