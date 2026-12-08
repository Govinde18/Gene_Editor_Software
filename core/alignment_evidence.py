"""Column-synchronous evidence; source coordinates never masquerade as realignment."""
from copy import deepcopy

GAPS='-.'


def validate_evidence(data):
    rows=data['rows'];n=len(rows);width=len(rows[0])
    quality=data.get('read_qualities')
    if quality is not None:
        if not isinstance(quality,list) or len(quality)!=n:raise ValueError('Read quality row count differs from the alignment')
        for row,values in zip(rows,quality):
            if not isinstance(values,list) or len(values)!=width or any(v is not None and (type(v) is not int or not 0<=v<=100) for v in values):raise ValueError('Quality tracks require one Phred value or null per alignment column')
            if any(c in GAPS and v is not None for c,v in zip(row,values)):raise ValueError('Gap columns cannot have a base-call Phred score')
    strands=data.get('read_strands')
    if strands is not None and (not isinstance(strands,list) or len(strands)!=n or any(type(v) is not int or v not in (-1,1) for v in strands)):raise ValueError('Invalid read orientations')
    coordinates=data.get('source_coordinates')
    if coordinates is not None:
        if not isinstance(coordinates,dict) or coordinates.get('version')!=1:raise ValueError('Invalid source-coordinate tracks')
        for key in ('positions','lengths','directions','labels'):
            if not isinstance(coordinates.get(key),list) or len(coordinates[key])!=n:raise ValueError('Source-coordinate row counts differ')
        for row,positions,length,direction,label in zip(rows,coordinates['positions'],coordinates['lengths'],coordinates['directions'],coordinates['labels']):
            if type(length) is not int or not 0<=length<=100000 or type(direction) is not int or direction not in (-1,1) or not isinstance(label,str) or len(label)>300:raise ValueError('Invalid source-coordinate description')
            if not isinstance(positions,list) or len(positions)!=width:raise ValueError('Source-coordinate columns differ')
            previous=None
            for c,position in zip(row,positions):
                if c in GAPS:
                    if position is not None:raise ValueError('Gap columns cannot refer to a source residue')
                else:
                    if type(position) is not int or not 0<=position<length:raise ValueError('Invalid source residue position')
                    if previous is not None and (position-previous)*direction<=0:raise ValueError('Source positions must follow their declared orientation')
                    previous=position
    descriptions=data.get('row_descriptions')
    if descriptions is not None and (not isinstance(descriptions,list) or len(descriptions)!=n or any(not isinstance(v,str) or len(v)>5000 or any(c in v for c in '\r\n') for v in descriptions)):raise ValueError('Invalid alignment row descriptions')
    if 'annotation_review' in data and type(data['annotation_review']) is not bool:raise ValueError('Invalid annotation review flag')
    quarantine=data.get('quarantined_metadata')
    if quarantine is not None:
        if not isinstance(quarantine,dict) or quarantine.get('version')!=1 or any(not isinstance(quarantine.get(key),str) or len(quarantine[key])>limit for key,limit in (('reason',5000),('source_name',300),('data',30_000_000))):raise ValueError('Invalid quarantined alignment evidence')


def starting_coordinates(data):
    positions=[];lengths=[]
    for row in data['rows']:
        i=0;values=[]
        for c in row:
            values.append(None if c in GAPS else i)
            if c not in GAPS:i+=1
        positions.append(values);lengths.append(i)
    return dict(version=1,positions=positions,lengths=lengths,directions=[1]*len(positions),labels=['Ungapped input row before column editing']*len(positions))


def take_columns(data,indices):
    """Slice every positional track together. Keep descriptive source annotations."""
    result=deepcopy(data)
    if indices==list(range(len(data['rows'][0]))):return result
    if 'source_coordinates' not in result:result['source_coordinates']=starting_coordinates(data)
    coordinates=result['source_coordinates']
    result['rows']=[''.join(row[i] for i in indices) for row in data['rows']]
    coordinates['positions']=[[row[i] for i in indices] for row in coordinates['positions']]
    if 'read_qualities' in result:result['read_qualities']=[[row[i] for i in indices] for row in result['read_qualities']]
    if 'stockholm' in result:
        annotation=result['stockholm']
        annotation['gc']={tag:''.join(value[i] for i in indices) for tag,value in annotation['gc'].items()}
        annotation['gr']=[{tag:''.join(value[i] for i in indices) for tag,value in row.items()} for row in annotation['gr']]
        result['annotation_review']=True
    result.pop('workspace',None)
    return result


def export_losses(data,fmt):
    losses=[]
    if 'read_qualities' in data:losses.append('Per-call Phred quality tracks')
    if 'source_coordinates' in data:losses.append('Original source-residue coordinates')
    if 'read_strands' in data:losses.append('Read-orientation evidence')
    if 'stockholm' in data and fmt!='stockholm':losses.append('Stockholm file, sequence and column annotations')
    if 'row_descriptions' in data and fmt not in ('fasta','stockholm'):losses.append('Sequence descriptions')
    if data.get('annotation_review'):losses.append('Column edits require review of structure/tree/source annotations; they were not recalculated')
    known={'format','version','names','rows','name','notes','molecule','workspace','read_qualities','read_strands','source_coordinates','stockholm','row_descriptions','annotation_review'}
    extra=[key for key,value in data.items() if key not in known and value]
    if extra:losses.append('Additional native metadata: '+', '.join(sorted(extra)))
    return losses
