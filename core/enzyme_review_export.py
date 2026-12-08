"""Bounded, source-identified cut-review exports; no cut recalculation."""
import csv,os,re,tempfile
from pathlib import Path
from datetime import datetime,timezone
from core.workspace_state import reference_hash


def validate_cut_rows(rows,length):
    if type(length) is not int or length<1:raise ValueError('A cut review requires a nonempty DNA sequence.')
    if len(rows)>200_000:raise ValueError('Whole-DNA review is limited to 200,000 cut groups. Choose a smaller enzyme set.')
    total=0;previous=-1
    for cut,text in rows:
        if type(cut) is not int or not previous<cut<=length or not isinstance(text,str):raise ValueError('Cut groups must have distinct, ordered coordinates inside the DNA.')
        previous=cut;total+=len(text)
    if total>20_000_000:raise ValueError('Whole-DNA review text exceeds 20 million characters. Choose a smaller enzyme set.')


def source_identity(sequence):
    return dict(name=sequence.name or 'Untitled DNA',length=len(sequence),topology=sequence.topology,sha256=reference_hash(sequence.seq))


def validate_identity(value,length):
    if value is None or value==dict(name='',length=length,topology='unknown',sha256=''):return dict(name='',length=length,topology='unknown',sha256='')
    if not isinstance(value,dict) or type(value.get('length')) is not int or value['length']!=length or value.get('topology') not in ('linear','circular') or not isinstance(value.get('name'),str) or len(value['name'])>1000 or not isinstance(value.get('sha256'),str) or re.fullmatch('[0-9a-f]{64}',value['sha256']) is None:
        raise ValueError('Invalid source identity for this cut review.')
    return {key:value[key] for key in ('name','length','topology','sha256')}


def enzyme_names(text,cut,length):
    suffix=f' ({cut+1:,})' if cut<length else f' (after {length:,})'
    return text[:-len(suffix)] if text.endswith(suffix) else text


def safe_cell(value):
    if isinstance(value,str) and value.lstrip().startswith(('=','+','-','@')):return "'"+value
    return value


def export_cut_review(path,rows,identity,start,end,review_scope,export_scope,filter_text,source_matches,captured_utc):
    if not isinstance(identity,dict) or type(identity.get('length')) is not int:raise ValueError('Invalid source identity.')
    length=identity['length'];identity=validate_identity(identity,length)
    validate_cut_rows(rows,length)
    if type(start) is not int or type(end) is not int or not 0<=start<end<=length or review_scope not in ('entire_dna','current_line') or export_scope not in ('all','matching','selected') or type(source_matches) is not bool or not isinstance(filter_text,str) or not isinstance(captured_utc,str):
        raise ValueError('Invalid cut-review export scope.')
    if review_scope=='entire_dna' and (start,end)!=(0,length):raise ValueError('Whole-DNA export must describe the complete source.')
    if any(not (start<=cut<end or cut==end==length) for cut,_ in rows):raise ValueError('A cut lies outside the reviewed range.')
    exported_utc=datetime.now(timezone.utc).isoformat()
    status='Current source matches this list.' if source_matches else 'Source changed or unavailable; opened snapshot retained.'
    path=Path(path).resolve();descriptor,temporary=tempfile.mkstemp(prefix='.enzyme-review-',dir=path.parent)
    try:
        with os.fdopen(descriptor,'w',encoding='utf-8',newline='') as stream:
            writer=csv.writer(stream,delimiter='\t',lineterminator='\n')
            writer.writerow(['source_name','reference_sha256','source_length_bp','topology','captured_utc','exported_utc','review_scope','review_start_1based','review_end_1based','export_scope','filter_text','source_matches_now','source_status','cut_boundary_0based','cut_before_base_1based','boundary_label','enzyme_names','saved_label'])
            for cut,text in rows:
                coordinate=f'before base {cut+1:,}' if cut<length else f'after base {length:,}'
                writer.writerow([safe_cell(x) for x in [identity['name'],identity['sha256'],length,identity['topology'],captured_utc,exported_utc,review_scope,start+1,end,export_scope,filter_text,source_matches,status,cut,cut+1 if cut<length else '',coordinate,enzyme_names(text,cut,length),text]])
        os.replace(temporary,path)
    finally:
        if os.path.exists(temporary):os.unlink(temporary)
    return len(rows)
