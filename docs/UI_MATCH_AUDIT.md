# UI comparison and evidence for Preview.69

This is a candidate audit, not a statement of complete SnapGene equivalence.
The launcher remains on the preceding validated release until the release gate
has verified the current source, native Windows behavior, packaged process and
visual review. `validation/preview-69-release-summary.json`, when produced by
that gate, records the actual activated executable and validation results.

| Area | Implemented in this update | Evidence / practical limit |
| --- | --- | --- |
| Split views | Remembered top-bottom and side-by-side Map/Sequence panes; shared DNA selection | `test_document_split_layout.py`; arbitrary pairs of view types remain unsupported |
| Map zoom | Pointer-anchored wheel zoom, fractional wheel input, interrupted-zoom handling | `test_map_navigation_motion.py`; independent 140 ms easing, not measured proprietary timing |
| Map selection | Single-click feature selection retains the map; double-click reaches the editor; drag selects DNA; background/Alt/middle drag pans | `test_map_feature_interaction.py`, `test_map_drag_selection.py`; circular Shift-feature selection uses our shortest-covering-arc convention |
| Selected-range feedback | Active-document coordinates, exact selected-base count and bounded multi-segment summary | `test_selection_status.py`; inactive-document updates do not overwrite the current status |
| Sequence lettering | Named and exact DNA font sizes; scaled protein symbols and codon hit rectangles | `test_sequence_font_navigation.py`; DNA sequence viewers and their read-only copies, not a universal font preference for every workspace |
| Width and scrolling | Visible wrap/fixed-width controls; custom 10–1,000-base widths; horizontal gestures | `test_sequence_line_controls.py`; unlimited unwrapped lines are not implemented |
| Overview navigation | Feature/primer lanes, selection/caret markers, viewport drag and keyboard browsing; optional exact-base hover text | `test_sequence_minimap_navigation.py`; this does not implement SnapGene's separate Focus-mode range handles or table filtering |
| Crowded annotations | Clickable map overflow notice and searchable enabled-annotation details with original coordinates | `test_map_details_navigation.py`; all enabled entries are listed, rather than falsely implying every label fits the map |
| Preview continuity | Same-input display refresh retains reading position and valid DNA/protein/primer selection; explicit tab return reveals the selected primer | `test_preview_reading_context.py`, `test_primer_reveal.py`; different or changed DNA cannot inherit stale context |
| Theme continuity | Stable stylesheet/native palette, live row recoloring, retained selection and disclosures; readable checked navigation glyphs | `test_theme_view_continuity.py`, `test_navigation_icon_contrast.py`; no claim that every legacy dialog has been matched pixel for pixel |
| Window bounds | Supported-desktop initial/restored geometry; first-show fitting for owned auxiliary windows | `test_window_view_shortcuts.py`, `test_owned_window_bounds.py`; later user resizing and native file dialogs are excluded |
| Wide-line rendering | 8 MB per cached line and 64 MB per-view image-cache budget; oversized lines paint directly; clipped glyphs are skipped | `test_sequence_render_budget.py`; model/annotation memory has separate costs |

Native window fitting was reviewed on the current 1,536 × 816 logical-pixel
work area. The main editor retains a 1,180 × 720 client-area minimum; this
release does not establish usability on work areas smaller than that minimum
plus native window borders. Smaller-display and higher-scaling layouts remain
part of the compatibility audit, rather than a claim of universal window fitting.

The tests named above live in `tests/`. They use generated sequences and compare
stored DNA/annotation records before and after display operations where relevant.
The full regression suite also checks the established cloning, editing, history,
file, recovery, alignment and RNA workflows. A focused check proves its stated
behavior; it does not prove all SnapGene features or every possible construct.

Current-desktop performance measurements are in
`validation/sequence-render-workload/report.json` and
`validation/ui-session-theme-document-profile-palette-r2.json`. They use generated
data and explicitly identify their workload. They are not cross-hardware speed
guarantees or comparative measurements of SnapGene performance.

The local basic SnapGene application confirmed the menu layout, named font-size
choices, map single-click selection and map feature double-click editor behavior.
No licensed cloning workflow was inferred from an inaccessible dialog. Official
references include [split windows](https://support.snapgene.com/hc/en-us/articles/10383851677972-View-a-Sequence-with-a-Split-Window),
[line width](https://support.snapgene.com/hc/en-us/articles/10383735425556-Adjust-the-Line-Width-in-Sequence-View),
[font size](https://support.snapgene.com/hc/en-us/articles/10383700880916-Set-the-Default-Font-Size-for-New-Files),
[minimap hover](https://support.snapgene.com/hc/en-us/articles/55326535686804-Show-or-Hide-the-Sequence-Preview-on-Minimap-Hover),
[feature-based region selection](https://support.snapgene.com/hc/en-us/articles/10384297596180-Extract-a-Region-in-a-Sequence-to-a-New-File)
and [Focus mode](https://support.snapgene.com/hc/en-us/articles/10384039074324-Focus-on-Region-aka-Zoom).

All new vector artwork and motion implementations are independent. Complete
proprietary graphics/animation identity, arbitrary split-view pairings, Focus-mode
filtering, and whole-application functional parity remain unproven or incomplete.
The existing cloning guides separately describe reaction-model bounds; a new UI
control does not establish experimental yield or an unsupported DNA preparation.
