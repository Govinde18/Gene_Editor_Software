"""Validated persistent read-placement and editor context."""
import hashlib,json


def reference_hash(seq):return hashlib.sha256(seq.encode('ascii')).hexdigest()


def validate_workspace(value,sequence):
    if not isinstance(value,dict) or len(json.dumps(value,allow_nan=False))>8_000_000:raise ValueError("Invalid or oversized workspace state")
    if not value:return {}
    if value.get("reference_sha256")!=reference_hash(sequence):raise ValueError("Workspace belongs to a different reference sequence")
    n=len(sequence)
    focus=value.get('focus')
    if focus is not None:
        if not isinstance(focus,dict) or type(focus.get('visible',False)) is not bool:raise ValueError('Invalid saved focus controls')
        region=focus.get('region')
        if region is not None:
            if not isinstance(region,list) or len(region)!=2 or any(type(x) is not int for x in region) or not 0<=region[0]<n or not 0<region[1]<=n:raise ValueError('Invalid saved focus region')
    if 'display' in value:
        from core.view_state import validate_display
        validate_display(value['display'])
    if type(value.get("caret",0)) is not int or not 0<=value.get("caret",0)<=n:raise ValueError("Invalid saved caret")
    ranges=value.get("ranges",[])
    if not isinstance(ranges,list) or len(ranges)>1000 or any(not isinstance(p,list) or len(p)!=2 or any(type(x) is not int for x in p) or not 0<=p[0]<p[1]<=n for p in ranges):raise ValueError("Invalid saved selection")
    result=value.get("read_alignment")
    if result:
        if not isinstance(result,dict) or result.get("length")!=n or len(result.get("depth",[]))!=n or not isinstance(result.get("reads"),list) or len(result["reads"])>30:raise ValueError("Invalid saved read alignment")
        if any(type(d) is not int or not 0<=d<=30 for d in result['depth']):raise ValueError("Invalid read depth")
        if type(result.get("max_depth")) is not int or not 0<=result["max_depth"]<=30:raise ValueError("Invalid maximum read depth")
        for r in result['reads']:
            if not isinstance(r.get("name"),str) or len(r['name'])>1000 or r.get('strand') not in (-1,1) or len(r.get('segments',[]))>20_000:raise ValueError("Invalid saved read")
            total=0
            for seg in r.get('segments',[]):
                a,s=seg.get('start'),seg.get('sequence')
                if type(a) is not int or not isinstance(s,str) or set(s)-set('ACGTNRYSWKMBDHV-') or not 0<=a<=a+len(s)<=n:raise ValueError("Invalid read placement")
                total+=len(s)
            if total>300_000:raise ValueError("Saved read exceeds length limit")
            for insertion in r.get('insertions',[]):
                if type(insertion.get('after')) is not int or not 0<=insertion['after']<=n:raise ValueError("Invalid read insertion")
    return value


def capture_tab(tab):
    from copy import deepcopy
    seq=tab.core.sequence
    if seq is None:return {}
    viewer=tab.seq_viewer;panel=viewer._read_alignment
    value=dict(reference_sha256=reference_hash(seq.seq),caret=viewer.caret(),ranges=[list(p) for p in viewer.canvas().selected_ranges()],nav=tab.nav_index())
    from ui.view_state import capture_display
    value['display']=capture_display(tab)
    region=viewer.canvas()._focus_region
    value['focus']=dict(visible=region is not None or not viewer._focus_controls.isHidden(),region=[region.start,region.end] if region is not None else None)
    if panel.result and panel.reference==seq.seq:value['read_alignment']=deepcopy(panel.result)
    return validate_workspace(value,seq.seq)


def restore_tab(tab,value):
    if not value or tab.core.sequence is None:return
    value=validate_workspace(value,tab.core.seq_str)
    focus=value.get('focus') or {}
    if focus.get('region') is not None and focus['region'][0]>=focus['region'][1] and not tab.core.sequence.is_circular:raise ValueError('Saved focus crosses the origin of a linear sequence')
    if value.get('read_alignment'):tab.seq_viewer.set_read_alignment(value['read_alignment'])
    if value.get('display'):
        from ui.view_state import restore_display
        restore_display(tab,value['display'])
    tab.seq_viewer.goto(value.get('caret',0))
    ranges=value.get('ranges',[])
    if ranges:tab.seq_viewer.canvas()._select_parts(ranges)
    if focus.get('region') is not None:
        start,end=focus['region']
        tab.seq_viewer.canvas().set_focus_region(start,end)
    tab.seq_viewer._focus_controls.setVisible(focus.get('visible',False))
    nav=value.get('nav',0)
    if type(nav) is int and 0<=nav<9:tab.set_nav(nav)
