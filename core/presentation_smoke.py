"""Frozen UI graphics and motion checks; no saved appearance preference writes."""
def run(window):
    import copy
    from pathlib import Path
    from PySide6.QtWidgets import QApplication,QLineEdit
    from PySide6.QtCore import QSize
    from PySide6.QtGui import QIcon
    from ui import theme,motion
    from ui.view_icons import view_icon
    from ui.map_widget import MapCanvas
    from ui.sequence_viewer import SequenceViewer
    from core.sequence import Sequence
    original_mode=next(mode for mode,action in window._toolbar_mode_actions.items() if action.isChecked())
    original_size=window._toolbar.iconSize();original_reduced=motion.reduced()
    source=window.current_tab().core.sequence;before=copy.deepcopy(source.to_dict()) if source is not None else None
    actions=list(window._toolbar.actions());checks=[]
    canvas=None;viewer=None;duplex=None
    try:
        for mode in ('icons','text','icons_text'):
            window._set_toolbar_display(mode,persist=False)
            assert window._toolbar.actions()==actions
        window._set_toolbar_small(False,persist=False);assert window._toolbar.iconSize()==QSize(24,24)
        window._set_toolbar_small(True,persist=False);assert window._toolbar.iconSize()==QSize(18,18)
        checks.append('toolbar icon/text and compact-size modes preserve shared command actions and document data')
        for scale in (1,2,3):
            pixmap=view_icon('save').pixmap(QSize(18,18),float(scale))
            assert pixmap.width()==18*scale and pixmap.devicePixelRatio()==scale
        assert not view_icon('save').pixmap(QSize(18,18),QIcon.Disabled).isNull()
        for name in ('close-light.svg','close-dark.svg'):
            path=Path(theme.__file__).resolve().parents[1]/'assets/ui'/name
            assert path.is_file() and not QIcon(str(path)).pixmap(16,16).isNull()
        field=QLineEdit(window);field.setFont(theme.mono_font(10));field.ensurePolished()
        assert field.font().family()==theme.mono_family();field.deleteLater()
        checks.append('original line artwork renders at native 1×/2×/3× density; packaged neutral close SVGs load')
        window._set_reduced_motion(False,persist=False)
        canvas=MapCanvas(window);canvas.zoom(1.5)
        window._set_reduced_motion(True,persist=False)
        assert canvas._zoom==canvas._zoom_target==1.5
        viewer=SequenceViewer(window);viewer.set_sequence(Sequence(seq='ACGT'*80));viewer.canvas().select_range(10,25)
        viewer.canvas().flash_position(18);assert viewer.canvas()._flash is None
        assert viewer.get_selected_ranges()==[(10,25)]
        checks.append('reduced motion settles an active map zoom and suppresses sequence flashes while retaining selected DNA')
        from ui.primer_duplex_view import PrimerDuplexView
        from core.primer_duplex import primer_duplex
        from core.primers import Primer
        from PySide6.QtTest import QTest
        from PySide6.QtCore import Qt
        duplex=PrimerDuplexView(window)
        template=Sequence(seq='ACGTTGCAAGTCCTGA',topology='linear')
        duplex.set_bases(primer_duplex(template,Primer(sequence='TTGG'+template.seq,start=0,end=16)))
        QTest.keyClick(duplex,Qt.Key_Home)
        for _ in range(4):QTest.keyClick(duplex,Qt.Key_Right,Qt.ShiftModifier)
        assert duplex.selected_text()=='TTGGA'
        QTest.keyClick(duplex,Qt.Key_A,Qt.ControlModifier)
        assert duplex.selected_text()=='TTGG'+template.seq
        duplex.set_bases(())
        assert duplex.selected_text()==''
        checks.append('primer duplex keyboard selection includes unpaired extensions in ordered oligo orientation and resets for a new site')
        from types import SimpleNamespace
        from ui.cloning_primer_dialog import CloningPrimerDialog
        planned=SimpleNamespace(name='Generated cloning primer',sequence='TTGG'+template.seq,overlap_region='TTGG',annealing_region=template.seq,tm_annealing=60.,tm_full=65.)
        review=CloningPrimerDialog(planned,'Generated prepared template',template.seq,parent=window)
        try:
            assert review.tabs.tabText(review.tabs.currentIndex())=='Primer Duplex'
            assert [b.state for b in review.duplex.bases]==['unpaired']*4+['match']*16
            QTest.keyClick(review.duplex,Qt.Key_A,Qt.ControlModifier)
            assert review.copy_selection.isEnabled() and review.duplex.selected_text()==planned.sequence
            QTest.keyClick(review.duplex,Qt.Key_Escape)
            assert not review.copy_selection.isEnabled()
        finally:review.close();review.deleteLater()
        checks.append('designed cloning primer review shows a literal planned duplex with selectable raised tails and selection-aware Copy controls')
        assert (source.to_dict() if source is not None else None)==before
    finally:
        window._set_reduced_motion(original_reduced,persist=False)
        window._set_toolbar_display(original_mode,persist=False)
        window._set_toolbar_small(original_size.width()==18,persist=False)
        if canvas is not None:canvas.close();canvas.deleteLater()
        if viewer is not None:viewer.close();viewer.deleteLater()
        if duplex is not None:duplex.close();duplex.deleteLater()
        QApplication.processEvents()
    from core.form_wheel_smoke import run as run_form_wheels
    checks.extend(run_form_wheels(window))
    from core.preview_inspection_smoke import run as run_preview_inspection
    checks.extend(run_preview_inspection(window))
    from core.feature_identity_smoke import run as run_feature_identity
    checks.extend(run_feature_identity(window))
    from core.inline_feature_smoke import run as run_inline_features
    checks.extend(run_inline_features(window))
    from core.primer_presentation_smoke import run as run_primer_presentation
    checks.extend(run_primer_presentation(window))
    from core.primer_colors_smoke import run as run_primer_colors
    checks.extend(run_primer_colors(window))
    from core.cloning_records_smoke import run as run_cloning_records
    checks.extend(run_cloning_records(window))
    from core.gibson_simulation_smoke import run as run_gibson_simulation
    checks.extend(run_gibson_simulation(window))
    return checks
