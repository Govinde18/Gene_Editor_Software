# Govinde Gene Editor — tester quick start

Open GovindeGeneEditor.exe. Keep the entire application folder, including
_internal, together. Python is not required. This is an unsigned Windows x64
preview for evaluation; Help → About identifies the exact version.
The public GPL candidate has 102 independent feature templates and never reads
another application's installed database. RNA editing and saved structures are
supported; new RNA folding is not included in the public build.

Suggested walkthrough:

1. Open a supplied example, then switch between Map, Sequence, Enzymes,
   Features, Primers and History. Check feature and amino acid selection.
2. Use Ctrl+F to find DNA and Ctrl+G to go to a position. Use Ctrl+Alt+Z to
   focus a sequence region; close Focus to restore the full reference.
3. Type or paste bases in viewing mode. Review the insertion, try Cancel,
   then apply an edit and check Undo/Redo. F2 enables direct editing.
4. Open Actions → PCR. Select saved primers or use Choose PCR Primers for
   a selected region. Inspect the annotated Product before creating it.
   Repeated sites require choosing a specific predicted product.
5. In Gibson, inspect the Vector and Fragment maps, choose PCR preparation
   and saved/custom primers, then review the product and junctions.
6. Save an edited copy as .gge, reopen it and check annotations, display
   context and history. Export a second copy in the required exchange format.
7. Try Print / Page Layout, review the selected coordinates, then Preview or
   export a PDF. Compare the exported bases and annotations with the document.
8. Try light/dark mode, narrow windows, keyboard navigation and a longer file.

For a problem report, include the About version, Windows display scaling,
the steps taken, expected behavior and a screenshot. A small generated example
that reproduces the issue is useful. Windowed diagnostics are stored under
%LOCALAPPDATA%\GovindeGeneEditor\logs, with a temporary-folder fallback.

The application has independently implemented, bounded workflows. Complete
SnapGene equivalence, a signed installer and clean-machine compatibility are
not established. Computational outputs do not establish experimental success.
See _internal\docs\DISTRIBUTION.md for release requirements and known limits.
