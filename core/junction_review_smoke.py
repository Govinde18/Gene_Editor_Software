"""Packaged coordinate-backed assembly review on generated DNA."""
import tempfile
from pathlib import Path


def run(window):
    from PySide6.QtWidgets import QApplication
    from core.assembly_junctions import read_junctions
    from core.file_io.project import write_project,read_project
    checks=[];tab=window.current_tab();panel=tab.cloning_panel;g=panel._gibson;g._workflow.preview();w=g._workflow;assert w._product is not None,g._result.toPlainText()
    product=w._product;data=read_junctions(product);assert len(data['junctions'])==2
    w.junctions.selectRow(0);QApplication.processEvents();assert len(w.previews[-1].viewer.get_selected_ranges())==2;assert w._product is product
    w.step_junction(1);w.junction_flank.setValue(10);assert w._product is product and w.assemble_button.isEnabled();checks.append('junction rows navigate planner-declared circular and internal product boundaries')
    w.copy_selected_junction();assert 'Product SHA-256' in QApplication.clipboard().text() and 'Assembly boundary review' in product.comments
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'junctions.gge';write_project(product,path,[]);assert read_junctions(read_project(path)[0])==data
    checks.append('native products retain coordinate-backed junction metadata and readable Notes')
    original=tab.core.seq_str;tab.core.sequence.seq='N'+original[1:];w.step_junction(1);assert w._product is None and not w.next_junction.isEnabled();tab.core.sequence.seq=original;tab.core._set_dirty(False)
    checks.append('changed source DNA clears stale junction navigation and assembly readiness')
    with tempfile.TemporaryDirectory() as folder:
        path=Path(folder)/'saved-junctions.gge';write_project(product,path,[])
        saved=window.new_tab(sequence=read_project(path)[0]);saved.core._set_dirty(False)
        assert saved._junction_button.isEnabled() and saved._junction_button.text()=='Junctions (2)'
        saved._junction_button.click();dialog=window._assembly_review_dialog;dialog.navigate()
        checks.append('saved products expose their coordinate-backed review directly in document navigation')
        assert len(saved.seq_viewer.get_selected_ranges())==2
        dialog.step(1);dialog.flank.setValue(10);dialog.copy_evidence()
        assert 'Product SHA-256' in QApplication.clipboard().text() and dialog.go.isEnabled()
        checks.append('saved assembly review reopens native junctions with linked sequence navigation and evidence copy')
        dialog.filter.setText('no matching junction evidence');assert not dialog.go.isEnabled() and not dialog.copy.isEnabled()
        assert dialog.visible_rows()==[];dialog.filter.clear();assert dialog.go.isEnabled()
        checks.append('junction filtering clears hidden selections and restores guarded navigation when cleared')
        from core.commands import ReplaceCommand
        saved.core.do(ReplaceCommand(0,1,'N'));dialog.navigate();assert not dialog.go.isEnabled() and not saved._junction_button.isEnabled()
        assert 'changed' in dialog.evidence() and dialog.snapshot.seq==product.seq
        saved.core.undo();assert saved._junction_button.isEnabled()
        dialog.reject();saved.core._set_dirty(False);window._close_tab(window._tabs.indexOf(saved))
        checks.append('saved assembly review preserves historical evidence while blocking changed-source navigation')
    return checks
