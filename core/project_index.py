"""Incremental local SQLite/trigram index with validated live-buffer overlays."""
from pathlib import Path
from dataclasses import asdict
import hashlib,json,os,re,sqlite3
from core.project_search import DNA_EXT,PROTEIN_EXT,COLLECTION_EXT,SKIP_DIRS,project_file_signature,_directory_link,_dna_hits,_ranges
from core.sequence import Sequence,normalize_dna,COMPLEMENT
from core.protein import ProteinRecord,read_protein,normalize_protein
from core.engine import CoreEngine
from core.sequence_collection import read_collection

RNA_EXT={'.ggrna','.frn'}
EXTRA_DNA={'.embl','.fastq','.fq'}


def compact_record(kind,record):
    if kind=='dna':
        data=record.to_dict() if hasattr(record,'to_dict') else record
        return {k:data.get(k,[] if k in ('features','primers') else 'linear' if k=='topology' else '') for k in ('name','seq','topology','features','primers')}
    data=asdict(record) if hasattr(record,'__dataclass_fields__') else record
    if kind=='alignment':
        from core.alignment_document import content
        fingerprint=hashlib.sha256(content(data).encode()).hexdigest() if 'rows' in data else data.get('content_sha256','')
        return dict(name=data.get('name','Alignment'),sequence='',content_sha256=fingerprint)
    return {k:data.get(k,'') for k in ('name','sequence')}


def buffer_hash(kind,data):return hashlib.sha256(json.dumps(compact_record(kind,data),sort_keys=True,separators=(',',':')).encode()).hexdigest()


def record_matches(kind,data,query,mode):
    if mode=='documents':
        if query.casefold() in data['name'].casefold():yield data['name'],[],0,None
        return
    if kind in ('rna','protein'):
        if mode!=kind:return
        text=data['sequence'];pattern=query
        if kind=='rna':
            model=Sequence(seq=text.replace('U','T'),topology='linear')
            for ranges,strand in _dna_hits(model,pattern.replace('U','T')):yield 'RNA pattern',ranges,strand,None
        else:
            for m in re.finditer('(?='+re.escape(pattern)+')',text):yield 'Protein pattern',[[m.start(),m.start()+len(pattern)]],0,None
        return
    if kind!='dna' or mode not in ('dna','features','primers'):return
    model=Sequence.from_dict(data)
    if mode=='dna':
        for ranges,strand in _dna_hits(model,query):yield 'DNA pattern',ranges,strand,None
    elif mode=='features':
        for i,f in enumerate(model.features):
            if query.casefold() in f.label.casefold():yield f.label,_ranges(f,len(model)),f.strand,['feature',i]
    else:
        seen=set()
        for i,p in enumerate(model.primers):
            if query.casefold() in p.name.casefold():
                ranges=_ranges(p,len(model)) if p.is_bound else [];seen.add((p.name,str(ranges),p.strand))
                yield p.name,ranges,p.strand,['primer',i]
        for i,f in enumerate(model.features):
            ranges=_ranges(f,len(model))
            if f.type=='primer_bind' and query.casefold() in f.label.casefold() and (f.label,str(ranges),f.strand) not in seen:
                yield f.label,ranges,f.strand,['feature',i]


def search_index(folder,query,mode='dna',recursive=True,index_path=None,overlays=None):
    root=Path(folder).resolve()
    if not root.is_dir():raise ValueError('Choose an existing project folder')
    if mode not in ('dna','rna','protein','features','primers','documents'):raise ValueError('Unknown project search mode')
    query=query.strip()
    if mode=='dna':query=normalize_dna(query)
    elif mode=='rna':
        from core.rna import normalize_rna
        query=normalize_rna(query)
    elif mode=='protein':query=normalize_protein(query)
    if not query or len(query)>500:raise ValueError('Use a search of 1–500 characters')
    overlays=overlays or []
    if len(overlays)>100 or sum(len(json.dumps(o)) for o in overlays)>10_000_000:raise ValueError('Open-buffer search exceeds 100 documents / 10 MB')
    if index_path:
        p=Path(index_path)
        if p.is_symlink():raise ValueError('Index path must not be a link')
        p.parent.mkdir(parents=True,exist_ok=True)
    db=sqlite3.connect(str(index_path) if index_path else ':memory:',timeout=2)
    errors=[];valid=[];files=records=bytes_read=symbols=0;reused=0;limit='';hits=[];skipped=0
    def error(path,e):
        nonlocal skipped
        skipped+=1
        if len(errors)<50:errors.append(dict(path=str(path),error=str(e)))
    try:
        db.execute('PRAGMA max_page_count=50000')
        db.execute('CREATE TABLE IF NOT EXISTS info (key TEXT PRIMARY KEY,value TEXT)')
        previous=db.execute("SELECT value FROM info WHERE key='root'").fetchone()
        if previous and previous[0]!=str(root):raise ValueError('Project index belongs to another folder')
        db.execute("INSERT OR REPLACE INTO info VALUES ('root',?)",(str(root),))
        db.execute('CREATE TABLE IF NOT EXISTS files (path TEXT PRIMARY KEY, signature TEXT)')
        db.execute('CREATE TABLE IF NOT EXISTS records (id INTEGER PRIMARY KEY,path TEXT,idx INTEGER,kind TEXT,data TEXT)')
        try:db.execute("CREATE VIRTUAL TABLE IF NOT EXISTS sequences USING fts5(sequence, tokenize='trigram')");fts=True
        except sqlite3.OperationalError:fts=False
        version=db.execute("SELECT value FROM info WHERE key='schema'").fetchone()
        if not version or version[0]!='2':
            db.execute('DELETE FROM records');db.execute('DELETE FROM files')
            if fts:db.execute('DELETE FROM sequences')
            db.execute("INSERT OR REPLACE INTO info VALUES ('schema','2')")
        eligible=DNA_EXT|EXTRA_DNA|PROTEIN_EXT|RNA_EXT|{'.ggecollection','.ggealign'}
        dirs_seen=entries=0
        for directory,dirs,names in os.walk(root,followlinks=False,onerror=lambda exc:error(exc.filename,exc)):
            dirs_seen+=1
            dirs[:]=[d for d in sorted(dirs) if d.lower() not in SKIP_DIRS and not _directory_link(Path(directory)/d)] if recursive else []
            if dirs_seen>4000:limit='4,000 directory limit';break
            for name in sorted(names):
                entries+=1
                if entries>100_000:limit='100,000 entry limit';break
                path=Path(directory)/name;ext=path.suffix.lower()
                if ext not in eligible:continue
                if files>=4000:limit='4,000 file limit';break
                files+=1
                try:
                    if path.is_symlink() or not path.resolve().is_relative_to(root):raise ValueError('Linked source skipped')
                    size=path.stat().st_size
                    if bytes_read+size>200_000_000:limit='200 MB source budget';break
                    bytes_read+=size;signature=project_file_signature(path);sig=json.dumps(signature,sort_keys=True)
                    old=db.execute('SELECT signature FROM files WHERE path=?',(str(path),)).fetchone()
                    if old and old[0]==sig:reused+=1
                    else:
                        if ext=='.ggecollection':
                            from core.collection_project import load_collection
                            items=[(e['kind'],compact_record(e['kind'],e['record'])) for e in load_collection(path)['entries']]
                        elif ext=='.ggealign':
                            from core.alignment_io import read_alignment
                            items=[('alignment',compact_record('alignment',read_alignment(path)))]
                        elif ext in PROTEIN_EXT:items=[('protein',compact_record('protein',read_protein(path)))]
                        elif ext in RNA_EXT:
                            from core.rna import load_rna
                            items=[('rna',compact_record('rna',load_rna(path)))]
                        elif ext in COLLECTION_EXT:
                            seqs=read_collection(path)
                            if len(seqs)==1:seqs=[CoreEngine().load_file(str(path))]
                            items=[('dna',compact_record('dna',s)) for s in seqs]
                        else:items=[('dna',compact_record('dna',CoreEngine().load_file(str(path))))]
                        if project_file_signature(path)!=signature:raise ValueError('Source changed while indexing')
                        old_ids=[row[0] for row in db.execute('SELECT id FROM records WHERE path=?',(str(path),))]
                        if fts:
                            for rowid in old_ids:db.execute('DELETE FROM sequences WHERE rowid=?',(rowid,))
                        db.execute('DELETE FROM records WHERE path=?',(str(path),))
                        for i,(kind,data) in enumerate(items):
                            cur=db.execute('INSERT INTO records(path,idx,kind,data) VALUES (?,?,?,?)',(str(path),i,kind,json.dumps(data)))
                            if fts:
                                text=data['seq'] if kind=='dna' else data['sequence']
                                if kind=='dna' and data.get('topology')=='circular':text+=text[:499]
                                db.execute('INSERT INTO sequences(rowid,sequence) VALUES (?,?)',(cur.lastrowid,text))
                        db.execute('INSERT OR REPLACE INTO files VALUES (?,?)',(str(path),sig))
                    valid.append(str(path))
                except (ValueError,OSError,TypeError,KeyError,IndexError) as exc:error(path,exc)
            if limit:break
        db.commit()
        candidates=None
        if fts and mode in ('dna','rna','protein') and len(query)>=3 and (mode=='protein' or set(query)<=set('ACGTU')):
            queries=[query]
            if mode=='dna':queries.append(query.translate(COMPLEMENT)[::-1])
            elif mode=='rna':queries.append(query.translate(str.maketrans('ACGU','UGCA'))[::-1])
            candidates=set()
            for q in queries:
                candidates.update(row[0] for row in db.execute('SELECT rowid FROM sequences WHERE sequences MATCH ?',('"'+q+'"',)))
        overlaid_paths={str(Path(o['path']).resolve()) for o in overlays if o.get('path')}
        def add(kind,data,common):
            nonlocal limit
            for label,ranges,strand,annotation in record_matches(kind,data,query,mode):
                hits.append(dict(common,label=label[:500],ranges=ranges,strand=strand,annotation=annotation))
                if len(hits)>=1000:limit='1,000 result limit';return
        for token in overlays:
            kind,data=token['kind'],token['record'];sig=buffer_hash(kind,data)
            common=dict(source='buffer',buffer_token=token['token'],signature=sig,path=token.get('path') or '[Unsaved] '+data['name'],root=str(root),record_index=0,collection=False,kind=kind,record_name=data['name'],mode=mode,length=len(data['seq'] if kind=='dna' else data['sequence']))
            add(kind,data,common)
            if len(hits)>=1000:break
        valid=set(valid)
        for rowid,path,i,kind,payload in db.execute('SELECT id,path,idx,kind,data FROM records'):
            if len(hits)>=1000:break
            if path not in valid or str(Path(path).resolve()) in overlaid_paths:continue
            data=json.loads(payload);text=data['seq'] if kind=='dna' else data['sequence'];records+=1;symbols+=len(text)
            if symbols>30_000_000:limit='30 million indexed-symbol search budget';break
            if candidates is not None and rowid not in candidates:continue
            signature=json.loads(db.execute('SELECT signature FROM files WHERE path=?',(path,)).fetchone()[0])
            common=dict(source='file',path=path,root=str(root),record_index=i,collection=db.execute('SELECT count(*) FROM records WHERE path=?',(path,)).fetchone()[0]>1,
                        record_name=data['name'],kind=kind,length=len(text),signature=signature,mode=mode)
            add(kind,data,common)
            if mode=='documents' and query.casefold() in Path(path).name.casefold() and query.casefold() not in data['name'].casefold():
                hits.append(dict(common,label=data['name'],ranges=[],strand=0,annotation=None))
        return dict(root=str(root),query=query,mode=mode,hits=hits[:1000],files=files,records=records,skipped=skipped,errors=errors,
                    truncated=bool(limit),limit_reason=limit,complete=not limit and not skipped,index_reused=reused,indexed=bool(index_path),fts=fts)
    finally:db.close()
