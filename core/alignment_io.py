"""Bounded alignment interchange independent of ungapped DNA documents."""
from io import StringIO
from pathlib import Path
import json
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

FORMATS={'.aln':'clustal','.sto':'stockholm','.phy':'phylip-relaxed','.nex':'nexus','.afa':'fasta'}
MAX_NATIVE_BYTES=30_000_000


def _native_json(text):
    try:return json.loads(text)
    except (ValueError,RecursionError,OverflowError) as exc:raise ValueError('Invalid native alignment JSON') from exc


def validate_alignment(data):
    if not isinstance(data,dict) or data.get('format')!='gge-alignment' or data.get('version')!=1:raise ValueError('Invalid native alignment')
    names,rows=data.get('names'),data.get('rows')
    if not isinstance(names,list) or not isinstance(rows,list) or not 1<=len(rows)<=200 or len(names)!=len(rows):raise ValueError('Use 1–200 named aligned sequences')
    if any(not isinstance(n,str) or not n.strip() or len(n)>200 or any(c in n for c in '\r\n\t') for n in names) or len(set(names))!=len(names):raise ValueError('Alignment names must be unique, nonempty, and on one line')
    if any(not isinstance(r,str) for r in rows) or not rows[0] or len(rows[0])>100_000 or len(rows)*len(rows[0])>2_000_000 or any(len(r)!=len(rows[0]) or set(r)-set('ABCDEFGHIJKLMNOPQRSTUVWXYZ*-?.') for r in rows):raise ValueError('Invalid alignment symbols, lengths or 2-million-cell limit')
    if data.get('molecule','DNA') not in ('DNA','RNA','protein'):raise ValueError('Specify DNA, RNA or protein alignment')
    for key,limit in (('name',200),('notes',50000)):
        if key in data and (not isinstance(data[key],str) or len(data[key])>limit):raise ValueError('Invalid alignment document metadata')
    molecule=data.get('molecule','DNA')
    alphabet=set('ACGTNRYSWKMBDHV-.?' if molecule=='DNA' else 'ACGUNRYSWKMBDHV-.?' if molecule=='RNA' else 'ABCDEFGHIJKLMNOPQRSTUVWXYZ*-?.')
    if any(set(r)-alphabet for r in rows):raise ValueError('Alignment symbols do not match the declared molecule type')
    from core.alignment_evidence import validate_evidence
    validate_evidence(data)
    if 'stockholm' in data:
        from core.stockholm_metadata import validate_stockholm
        validate_stockholm(data['stockholm'],names,len(rows[0]))
    try:encoded=json.dumps(data,separators=(',',':'),allow_nan=False)
    except (TypeError,ValueError,RecursionError,OverflowError) as exc:raise ValueError('Alignment metadata must be finite, bounded JSON data') from exc
    if len(encoded.encode())>MAX_NATIVE_BYTES:raise ValueError('Native alignment exceeds 30 MB; save a smaller alignment or region')
    validate_context(data)
    return data


def validate_context(data):
    value=data.get('workspace',{})
    if not isinstance(value,dict):raise ValueError('Invalid alignment editor context')
    if not value:return value
    for key,maximum in (('row',len(data['rows'])-1),('start',len(data['rows'][0])-1),('end',len(data['rows'][0]))):
        if type(value.get(key)) is not int or not 0<=value[key]<=maximum:raise ValueError('Invalid alignment selection')
    if value['end']<=value['start']:raise ValueError('Invalid alignment column range')
    for key in ('evidence','quality'):
        if key in value and type(value[key]) is not bool:raise ValueError('Invalid alignment evidence display preference')
    if 'quality_threshold' in value and (type(value['quality_threshold']) is not int or not 0<=value['quality_threshold']<=60):raise ValueError('Invalid alignment quality threshold')
    if 'block_columns' in value and value['block_columns'] not in ('Fit width','40','60','80','120'):raise ValueError('Invalid alignment block width')
    return value


def read_alignment(path,molecule='DNA'):
    path=Path(path)
    limit=MAX_NATIVE_BYTES if path.suffix.lower()=='.ggealign' else 15_000_000
    if path.stat().st_size>limit:raise ValueError(f'Alignment file exceeds {limit//1000000} MB')
    text=path.read_text(encoding='utf-8-sig')
    if path.suffix.lower()=='.ggealign':return validate_alignment(_native_json(text))
    fmt=FORMATS.get(path.suffix.lower())
    if fmt is None:raise ValueError('Choose Clustal, Stockholm, relaxed PHYLIP, Nexus, aligned FASTA or .ggealign')
    try:alignment=AlignIO.read(StringIO(text),fmt)
    except (TypeError,AssertionError,KeyError,IndexError) as exc:raise ValueError('Invalid alignment or annotation lengths: '+str(exc)) from exc
    symbols=set(''.join(str(r.seq).upper() for r in alignment))-set('-?.')
    if symbols-set('ACGTUNRYSWKMBDHV'):molecule='protein'
    elif 'U' in symbols and 'T' not in symbols:molecule='RNA'
    data=dict(format='gge-alignment',version=1,names=[r.id for r in alignment],rows=[str(r.seq).upper() for r in alignment],molecule=molecule,
        notes='Imported aligned sequences. Save natively to retain evidence and supported annotations.')
    if fmt=='stockholm':
        from core.stockholm_metadata import parse_metadata
        data['stockholm']=parse_metadata(text,data['names'],len(data['rows'][0]))
    elif fmt=='fasta' and any(r.description!=r.id for r in alignment):data['row_descriptions']=[r.description for r in alignment]
    return validate_alignment(data)


def prepare_alignment_export(data,path):
    data=validate_alignment(data);path=Path(path)
    if path.suffix.lower()=='.ggealign':return json.dumps(data,separators=(',',':'),ensure_ascii=False,allow_nan=False),[]
    fmt=FORMATS.get(path.suffix.lower())
    if fmt is None:raise ValueError('Unsupported alignment output format')
    if any(any(c.isspace() for c in name) for name in data['names']):raise ValueError('Use whitespace-free record names for standard alignment export')
    from core.alignment_evidence import export_losses
    losses=export_losses(data,fmt)
    if fmt=='stockholm':
        from core.stockholm_metadata import render_stockholm
        return render_stockholm(data),losses
    descriptions=data.get('row_descriptions',['']*len(data['rows']))
    alignment=MultipleSeqAlignment([SeqRecord(Seq(row),id=name,description=description,annotations={'molecule_type':data.get('molecule','DNA')}) for name,row,description in zip(data['names'],data['rows'],descriptions)])
    out=StringIO();AlignIO.write(alignment,out,fmt);return out.getvalue(),losses


def write_alignment(data,path,allow_loss=False):
    from core.protein import _atomic_text
    text,losses=prepare_alignment_export(data,path)
    if losses and not allow_loss:raise ValueError('Export needs review: '+ '; '.join(losses)+'. Native .ggealign retains this evidence.')
    _atomic_text(path,text)


def recover_alignment_metadata(path):
    """Recover valid sequences without assigning unverifiable positional evidence."""
    path=Path(path)
    if path.suffix.lower()!='.ggealign' or path.stat().st_size>MAX_NATIVE_BYTES:raise ValueError('Choose a native alignment within the 30 MB limit')
    data=_native_json(path.read_text(encoding='utf-8-sig'))
    if not isinstance(data,dict):raise ValueError('Invalid native alignment')
    basic={'format','version','names','rows','name','notes','molecule'}
    recovered={key:value for key,value in data.items() if key in basic};validate_alignment(recovered)
    try:validate_alignment(data)
    except ValueError as exc:reason=str(exc)
    else:raise ValueError('This alignment has valid metadata; open it normally')
    optional={key:value for key,value in data.items() if key not in basic}
    recovered['name']=(data.get('name','Alignment')+' recovered')[:200]
    recovered['quarantined_metadata']=dict(version=1,reason=reason[:5000],source_name=path.name,
        data=json.dumps(optional,separators=(',',':'),ensure_ascii=False))
    return validate_alignment(recovered)
