# Windows keyboard commands

Help → Keyboard Shortcuts lists and filters the app's installed menu bindings.
The main commands below were compared with the locally installed SnapGene Viewer
on 26 November 2026. The [SnapGene shortcut guide](https://support.snapgene.com/hc/en-us/articles/10384383146516-Keyboard-and-Gesture-Shortcuts)
also explains its Help summary and menu labels.

| Keys | Behavior in this app |
| --- | --- |
| Ctrl+1 / 2 / 3 / 4 / 5 / 6 | Map / Sequence / Enzymes / Features / Primers / History |
| Ctrl+[ / Ctrl+] | Previous / next view |
| Ctrl+Shift+[ / Ctrl+Shift+] | Previous / next document, or construct inside the focused cloning workflow |
| Ctrl+Shift+1…9 | Numbered document, or construct inside the focused cloning workflow |
| Ctrl+/ | Toggle linked Map + Sequence split |
| Ctrl+= / Ctrl++ / Ctrl+− | Increase / decrease lettering in the focused sequence view, or zoom the focused map |
| Ctrl+0 | Restore Normal (12 pt) lettering in the active sequence view |
| Ctrl+wheel | Resize lettering in a sequence canvas |
| Shift+wheel / horizontal trackpad | Scroll a wide fixed-width sequence line horizontally |
| Arrow / Page / Home / End on minimap | Browse without moving the caret or selected DNA |
| Ctrl+T | Add Feature |
| Ctrl+R | Add Primer; does not reverse-complement DNA |
| Ctrl+Shift+T / Ctrl+Shift+R | Duplicate selected feature / primer as one undoable annotation addition |
| Ctrl+E | Choose Enzymes; does not toggle DNA editing |
| Ctrl+Shift+E | Whole-document restriction enzyme review |
| Ctrl+F | Find DNA |
| Ctrl+Alt+F | Find protein in visible translations |
| Ctrl+Shift+F | Find feature, primer or enzyme names together |
| Ctrl+G | Focus the sequence position control |
| Ctrl+Shift+. | Select a one-based, inclusive range |
| Ctrl+Alt+Z / Ctrl+Alt+= | Toggle Focus Sequence on Region in the document or focused cloning preview |
| Ctrl+I | Review inserted/replacement bases in an editable source document |
| Ctrl+Shift+C / Ctrl+Shift+V | Copy / paste reverse-complement DNA |
| Ctrl+Alt+3 | Toggle three-letter amino acid labels in the active sequence canvas |
| Alt+Left / Right | Move three bases |
| Alt+Shift+Left / Right | Extend or shorten selection by three bases |
| Ctrl+Up / Down | Increase / decrease sequence bases per line by one |
| Shift+Enter in Find | Previous match |
| Escape in Find | Hide Find; Ctrl+F reopens it |
| Ctrl+D / Ctrl+J / Ctrl+K | PCR / primer-directed mutagenesis / Make Protein |

Standard file, undo/redo and clipboard shortcuts remain available. Focused text
fields retain their own selection, copy, paste and undo. Primer-list Copy returns
the ordered oligo. Prepared/product sequence views remain read-only. A shortcut
for an unavailable view in a cloning preview leaves the source document alone.
Copy in other tables returns selected visible cells. Reverse-complement Paste
does not replace clipboard contents. Annotation-selection guards still apply.

App-specific additions: F2 toggles DNA editing; Ctrl+Alt+N creates an empty tab;
Ctrl+Alt+Shift+F searches a project; Ctrl+Shift+D changes the theme. Ctrl+Tab /
Ctrl+Shift+Tab remain navigation aliases. Alt+1…6 remain document view aliases.
Windows shifted number/bracket keys are handled in detached cloning dialogs,
and switching to Sequence via its shortcut focuses the nucleotide canvas.

Remaining differences include unsupported SnapGene commands/windows, trackpad
gestures, advanced Alt-menu variants, split-window pane-specific navigation,
zoom/focus-region controls, alignment-row reordering shortcuts and inverted-gel
printing. This update does not claim complete shortcut or visual equivalence.

In cloning preview annotation tables, Enter inspects the selected visible record; arrows, Home/End and Page Up/Down browse records and highlight their map regions. Ctrl+4/Ctrl+5 focus Features/Primers. Enter with no selected row cannot trigger a parent dialog’s default action. Primer duplexes support Ctrl+A/C, Shift+arrows, Home/End and Escape to clear selection.
