"""Capture and batch-restore existing view controls without editing sequence data."""
from core.view_state import FLAGS,validate_display


def capture_display(tab):
    v=tab.seq_viewer;r=v._read_alignment
    data=dict(version=1,split_view=getattr(tab,'_split_view',False),flags={name:getattr(v,'_act_'+name).isChecked() for name in FLAGS},
        frames=[f for f,a in v._frame_actions.items() if a.isChecked()],code=v._genetic_code,
        orf_minimum=v._orf_minimum,orf_only=v._orf_only,orf_require_start=v._orf_require_start,
        color_mode=v._canvas._color_mode,width=v._canvas._fixed_width or 0,font_size=v._canvas._font.pointSize(),group_bases=v._canvas._group_bases,
        search=dict(mode=v._search_mode.currentText(),text=v._find.text()[:500],visible=not v._searchbar.isHidden()),
        read_review=dict(row=max(0,r.selector.currentIndex()),matches=r.matches.isChecked(),highlight=r.highlight.isChecked()),
        enzymes=dict(set=tab.restriction_panel.current_set(),checked=tab.restriction_panel.checked_enzymes()))
    for key,action in (('features','feat'),('enzymes','enz'),('primers','prim'),('labels','lbl')):data['map_'+key]=getattr(tab.map,'_act_'+action).isChecked()
    if hasattr(tab,'_split_layout'):data.update(tab._split_layout.capture())
    return validate_display(data)


def restore_display(tab,data):
    validate_display(data);v=tab.seq_viewer
    if hasattr(tab,'_split_layout'):tab._split_layout.restore(data)
    tab.set_split_view(data.get('split_view',False))
    for name,checked in data.get('flags',{}).items():
        action=getattr(v,'_act_'+name);action.blockSignals(True);action.setChecked(checked);action.blockSignals(False)
    for frame,action in v._frame_actions.items():action.blockSignals(True);action.setChecked(frame in data.get('frames',[]));action.blockSignals(False)
    v._genetic_code=data.get('code',1);v._code_actions[v._genetic_code].setChecked(True)
    v._orf_minimum=data.get('orf_minimum',75);v._orf_only=data.get('orf_only',False);v._orf_require_start=data.get('orf_require_start',True)
    v._canvas._color_mode=data.get('color_mode','Nucleotide Colors')
    for mode,action in v._color_actions.items():action.setChecked(mode==v._canvas._color_mode)
    width=data.get('width',0);v._canvas.set_line_width(width or None)
    v._canvas.set_font_size(data.get('font_size',12))
    v._act_grouped.setChecked(data.get('group_bases',False))
    v._canvas.set_base_groups(data.get('group_bases',False))
    for action in v._width_group.actions():action.setChecked(action.data()==width)
    if data.get('enzymes') is not None:
        missing=tab.restriction_panel.restore_display_choice(data['enzymes'])
        if missing:tab.status_message.emit(f'{len(missing)} saved enzymes are unavailable in this catalogue; supported selections were restored.')
    for key,action in (('features','feat'),('enzymes','enz'),('primers','prim'),('labels','lbl')):
        if 'map_'+key in data:getattr(tab.map,'_act_'+action).setChecked(data['map_'+key])
    review=data.get('read_review',{});r=v._read_alignment
    r.selector.setCurrentIndex(min(review.get('row',0),r.selector.count()-1));r.matches.setChecked(review.get('matches',False));r.highlight.setChecked(review.get('highlight',True))
    v._search_mode.blockSignals(True);v._search_mode.setCurrentText(data.get('search',{}).get('mode','DNA'));v._search_mode.blockSignals(False)
    v._find.blockSignals(True);v._find.setText(data.get('search',{}).get('text',''));v._find.blockSignals(False)
    v._searchbar.setVisible(data.get('search',{}).get('visible',bool(v._find.text())))
    v._apply_options()
