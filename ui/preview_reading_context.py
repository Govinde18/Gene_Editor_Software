"""Retain inspection context only when the same input still contains the same DNA."""
import json


def origin(source):return getattr(source,'_gge_preview_origin',source)
def dna_key(source):
    return None if source is None else (source.seq,source.topology,source.file_metadata.get('strandedness','double'))


def feature_key(feature):
    if feature is None:return None
    return (feature.type,feature.start,feature.end,feature.strand,tuple(tuple(part) for part in feature.parts),json.dumps(feature.qualifiers,sort_keys=True))


def primer_key(primer):
    return None if primer is None else (primer.sequence,primer.start,primer.end,primer.strand)


def unique(records,key,target):
    if target is None:return None
    matches=[record for record in records if key(record)==target]
    return matches[0] if len(matches)==1 else None


def capture(canvas,source):
    if source is None or canvas.sequence is None or dna_key(source)!=dna_key(canvas.sequence):return None
    line=canvas.first_visible_line();protein=canvas._protein_selection;protein_state=None
    if protein:
        key,a,b=protein;records,_,_=canvas._protein_records(key)
        feature=next((feature for feature in canvas.sequence.features if id(feature)==key[1]),None) if key[0]=='cds' else None
        protein_state=(key if key[0]=='frame' else ('cds',feature_key(feature)),a,b,tuple(records[a:b+1]),canvas._protein_anchor,canvas._protein_focus)
    return dict(origin=origin(source),dna=dna_key(source),caret=canvas._caret,anchor=canvas._anchor,selection=canvas._sel,
        parts=list(canvas._selection_parts),base=line*canvas._bases_per_line,
        relative=canvas.verticalScrollBar().value()-canvas._line_offsets[line],horizontal=canvas.horizontalScrollBar().value(),
        feature=feature_key(canvas._active_feature),primer=primer_key(canvas._active_primer),primer_site=canvas._active_primer_site,protein=protein_state)


def restore(canvas,source,state):
    if state is None or origin(source) is not state['origin'] or dna_key(source)!=state['dna'] or dna_key(canvas.sequence)!=state['dna']:return False
    resolved_primer=canvas._active_primer
    canvas._clear_annotation_selection()
    canvas._active_feature=unique(canvas.sequence.features,feature_key,state['feature'])
    canvas._active_primer=unique(canvas.sequence.primers,primer_key,state['primer'])
    # The preview has already resolved its selected source record by identity.
    # Keep that exact new display record when equal binding aliases make a
    # value-only lookup ambiguous; never choose an arbitrary duplicate.
    if canvas._active_primer is None and state['primer'] is not None and primer_key(resolved_primer)==state['primer']:
        canvas._active_primer=resolved_primer
    if canvas._active_primer is not None:canvas._active_primer_site=state['primer_site']
    protein=state['protein']
    if protein:
        stored,a,b,old_records,anchor,focus=protein
        if stored[0]=='frame':key=stored if stored[1] in canvas._visible_frames else None
        else:
            feature=unique(canvas.sequence.features,feature_key,stored[1]);key=('cds',id(feature)) if feature is not None else None
        if key is not None:
            records,_,_=canvas._protein_records(key)
            if a<=b<len(records) and tuple(records[a:b+1])==old_records:
                canvas._protein_selection=(key,a,b);canvas._protein_anchor=(key,anchor[1]) if anchor else None;canvas._protein_focus=focus
    canvas._selection_parts=list(state['parts']);canvas._sel=state['selection'];canvas._caret=state['caret'];canvas._anchor=state['anchor']
    canvas._emit_selection()
    canvas.scroll_overview_to(state['base']);line=min(canvas.n_lines-1,state['base']//canvas._bases_per_line)
    if line>=0:canvas.verticalScrollBar().setValue(canvas._line_offsets[line]+min(state['relative'],canvas.line_geometry(line).height-1))
    canvas.horizontalScrollBar().setValue(state['horizontal']);canvas.viewport().update();return True
