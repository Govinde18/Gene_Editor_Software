"""Exact feature actions and undoable visibility in the packaged application."""
def run(window):
    import copy
    from PySide6.QtCore import Qt
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.features import Feature
    from ui.feature_panel import FeaturePanel
    a=Feature(name='Duplicate feature',start=10,end=30);b=a.copy()
    core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*30,features=[a,b]));history=len(core.history)
    core.remove_feature(b.copy());assert len(core.history)==history and len(core.sequence.features)==2
    core.remove_feature(b);assert len(core.sequence.features)==1 and core.sequence.features[0] is a
    core.undo();assert len(core.sequence.features)==2
    checks=['feature Delete rejects stale equal copies and removes the exact second duplicate as an undoable edit']
    a,b=core.sequence.features;edited=core.update_feature(b,b.copy(name='Edited second'))
    assert core.sequence.features[0] is a and edited is core.sequence.features[1] and edited.name=='Edited second'
    core.undo();assert [f.name for f in core.sequence.features]==['Duplicate feature']*2
    checks.append('feature Edit targets the exact duplicate, returns the installed record and supports Undo')
    panel=FeaturePanel(core,parent=window)
    try:
        panel.refresh();a,b=core.sequence.features;panel.select_feature(b,show_card=False)
        assert panel._selected_feature() is b and panel._table.currentRow()==1
        history=len(core.history);panel._toggle_visibility(1)
        assert a.visible and not b.visible and core.dirty and len(core.history)==history+1
        core.undo();assert all(f.visible for f in core.sequence.features)
        assert panel._table.item(1,0).checkState()==Qt.Unchecked
        before=copy.deepcopy(core.sequence.to_dict());panel.select_feature(core.sequence.features[1].copy(),show_card=False)
        panel._delete_feature();assert core.sequence.to_dict()==before
        checks.append('feature-panel selection preserves exact identity; eye visibility is undoable and stale equal selection cannot delete a record')
        panel._clear_checked();a,b=core.sequence.features;before=copy.deepcopy(core.sequence.to_dict());history=len(core.history)
        panel._table.item(1,0).setCheckState(Qt.Checked)
        assert panel._action_features()==[b] and core.sequence.to_dict()==before and len(core.history)==history
        assert all(f.visible for f in core.sequence.features)
        checks.append('feature action checkboxes select exact records without changing visibility, DNA, annotations or document history')
        panel._hide_action.trigger();assert a.visible and not b.visible and len(core.history)==history+1
        core.undo();assert core.sequence.to_dict()==before
        panel._select_all_matching();history=len(core.history);panel._delete_action.trigger()
        assert not core.sequence.features and len(core.history)==history+1
        core.undo();assert core.sequence.to_dict()==before
        checks.append('checked-feature Show/Hide and Delete use exact batch edits with one Undo step and recover both duplicate annotations')
    finally:panel.close();panel.deleteLater()
    return checks
