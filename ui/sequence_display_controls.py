"""Functional dropdowns beside the sequence display toggles."""
from PySide6.QtWidgets import QMenu,QDialog
from PySide6.QtGui import QActionGroup
from core.commands import DocumentCommand


COLOR_MODES=("History Colors","Custom DNA Colors","GC Content","Purine/Pyrimidine","Nucleotide Colors")


def set_color_mode(viewer,mode):
    viewer._canvas._color_mode=mode
    viewer._act_colors.setChecked(True)
    for name,action in getattr(viewer,"_color_actions",{}).items():action.setChecked(name==mode)
    viewer._canvas._cache.clear();viewer._canvas.viewport().update()
    viewer.color_mode_changed.emit(mode,True)


def set_dna_color(viewer):
    if viewer.core is None or viewer.sequence is None:return
    ranges=viewer.get_selected_ranges()
    if not ranges:
        viewer._canvas.selection_notice.emit("Select DNA bases to set their colour");return
    from .sequence_display_dialogs import DNAColorDialog
    dialog=DNAColorDialog(viewer)
    if dialog.exec()!=QDialog.Accepted:return
    apply_dna_color(viewer,ranges,dialog.color.name(),(0,1,-1)[dialog.strand.currentIndex()])


def apply_dna_color(viewer,ranges,color,strand=0):
    from core.display_annotations import remove_colors
    ranges=[(a,b) for a,b in ranges if 0<=a<b<=len(viewer.sequence)]
    if not ranges:return
    def mutate(sequence):
        sequence.dna_colors=remove_colors(sequence.dna_colors,ranges,strand)
        sequence.dna_colors.extend(dict(start=a,end=b,color=color,strand=strand) for a,b in ranges)
    viewer.core.do(DocumentCommand("colors","Set custom DNA colour",mutate,ranges[0][0]))
    set_color_mode(viewer,"Custom DNA Colors")


def clear_dna_colors(viewer):
    if viewer.core is None or viewer.sequence is None:return
    from core.display_annotations import remove_colors
    ranges=viewer.get_selected_ranges()
    if not ranges:
        viewer._canvas.selection_notice.emit("Select DNA bases to clear their custom colours");return
    viewer.core.do(DocumentCommand("colors","Clear selected DNA colours",
        lambda seq:setattr(seq,"dna_colors",remove_colors(seq.dna_colors,ranges)),ranges[0][0]))


def hybridization_dialog(viewer):
    if viewer.core is None or viewer.sequence is None:return
    from .hybridization_dialog import HybridizationDialog
    HybridizationDialog(viewer.core,viewer).exec()


def translation_options(viewer):
    from .sequence_display_dialogs import TranslationOptionsDialog
    dialog=TranslationOptionsDialog(viewer)
    if dialog.exec()!=QDialog.Accepted:return
    viewer._orf_minimum=dialog.minimum.value()*3;viewer._orf_require_start=dialog.require.isChecked()
    viewer._genetic_code=dialog.code.currentData()
    viewer._code_actions[viewer._genetic_code].setChecked(True)
    viewer._act_alternative_starts.blockSignals(True)
    viewer._act_alternative_starts.setChecked(dialog.starts.currentIndex()==1)
    viewer._act_alternative_starts.blockSignals(False);viewer._apply_options()


def orfs_only(viewer):
    viewer._set_translation_frames(())
    viewer._orf_only=True
    viewer._act_orfs.blockSignals(True);viewer._act_orfs.setChecked(True);viewer._act_orfs.blockSignals(False)
    viewer._apply_options()


def orf_summary(viewer):
    if viewer.sequence is None:return
    from smart_tools.sequence_tracks import find_orfs_top_coordinates
    from .sequence_display_dialogs import ORFSummaryDialog
    orfs=find_orfs_top_coordinates(viewer.sequence.seq,viewer.sequence.is_circular,
        viewer._orf_minimum,viewer._genetic_code,viewer._act_alternative_starts.isChecked(),viewer._orf_require_start)
    ORFSummaryDialog(orfs,viewer).exec()


def build_menus(viewer):
    primers=QMenu(viewer);primers.addAction("Hybridization Parameters…",lambda:hybridization_dialog(viewer))
    colors=QMenu(viewer);group=QActionGroup(viewer);group.setExclusive(True);viewer._color_actions={}
    for mode in COLOR_MODES:
        action=colors.addAction(mode);action.setCheckable(True);group.addAction(action)
        action.setChecked(mode==viewer._canvas._color_mode)
        action.triggered.connect(lambda checked=False,m=mode:set_color_mode(viewer,m));viewer._color_actions[mode]=action
    colors.addSeparator();colors.addAction("Set DNA Color…",lambda:set_dna_color(viewer))
    colors.addAction("Clear Selected DNA Colors",lambda:clear_dna_colors(viewer))
    colors.setToolTipsVisible(True)
    viewer._color_actions["History Colors"].setToolTip("Orange marks surviving locally inserted/replaced bases. Imported SnapGene history/provenance is not interpreted.")
    viewer._color_actions["Custom DNA Colors"].setToolTip("Per-region, per-strand colours; save as a Govinde (.gge) document to retain them.")
    features=QMenu(viewer);features.addAction(viewer._act_feat);features.addAction(viewer._act_feature_trans)
    enzymes=QMenu(viewer)
    enzymes.aboutToShow.connect(lambda:populate_enzyme_menu(viewer,enzymes))
    return dict(primers=primers,colors=colors,translations=viewer._translation_menu,features=features,enzymes=enzymes)


def populate_enzyme_menu(viewer,menu):
    menu.clear();panel=getattr(viewer,"_restriction_panel",None)
    if panel is None:
        action=menu.addAction("Enzyme sets are available in a document window");action.setEnabled(False)
        menu.addSeparator()
        review=menu.addAction('Review Enzymes on Current Line…',viewer.review_enzyme_line)
        review.setEnabled(viewer.sequence is not None and bool(len(viewer.sequence)))
        document=menu.addAction('Review Enzymes in Entire DNA…',viewer.review_enzyme_document)
        document.setEnabled(viewer.sequence is not None and bool(len(viewer.sequence)))
        return
    for name in panel.set_names():
        action=menu.addAction(name);action.setCheckable(True);action.setChecked(name==panel.current_set())
        action.triggered.connect(lambda checked=False,n=name:panel.select_set(n))
        if name in ("All Commercial","Nonredundant Commercial","New England Biolabs","Thermo Fisher Scientific"):
            action.setToolTip("Within the bundled enzyme database; supplier availability uses the installed Biopython/REBASE snapshot, not a live catalogue.")
    menu.setToolTipsVisible(True)
    menu.addSeparator();menu.addAction("Choose Enzymes…",viewer.enzymes_requested.emit)
    review=menu.addAction('Review Enzymes on Current Line…',viewer.review_enzyme_line)
    review.setEnabled(viewer.sequence is not None and bool(len(viewer.sequence)))
    document=menu.addAction('Review Enzymes in Entire DNA…',viewer.review_enzyme_document)
    document.setEnabled(viewer.sequence is not None and bool(len(viewer.sequence)))
