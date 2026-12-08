"""Transactional central primer catalogue; parameters stay separate from binding sites."""
from pathlib import Path
import sqlite3,json,uuid,time,csv,io
from core.sequence import normalize_dna


def primer_entry(data):
    if not isinstance(data,dict):raise ValueError('Invalid primer entry')
    name=data.get('name','');sequence=normalize_dna(data.get('sequence',''))
    if not isinstance(name,str) or not name.strip() or len(name)>200 or any(c in name for c in '\r\n\t') or not 8<=len(sequence)<=300:raise ValueError('Use a single-line name and an 8–300 nt primer sequence')
    labels=data.get('labels',[])
    if isinstance(labels,str):labels=[v.strip() for v in labels.split(';') if v.strip()]
    if not isinstance(labels,list) or len(labels)>30 or any(not isinstance(v,str) or len(v)>100 for v in labels):raise ValueError('Use up to 30 short primer labels')
    notes=data.get('notes','');stock=data.get('stock','')
    if not isinstance(notes,str) or not isinstance(stock,str) or len(notes)>5000 or len(stock)>500:raise ValueError('Primer notes/stock information is too long')
    return dict(name=name.strip(),sequence=sequence,labels=sorted(set(labels)),notes=notes,stock=stock)


class PrimerDatabase:
    def __init__(self,path):
        self.path=Path(path);self.path.parent.mkdir(parents=True,exist_ok=True)
        if self.path.is_symlink():raise ValueError('Primer database must not be a link')
        self.db=sqlite3.connect(str(self.path),timeout=5);self.db.row_factory=sqlite3.Row
        self.db.create_function('primer_label',2,lambda labels,label:label in json.loads(labels),deterministic=True)
        self.db.execute('PRAGMA foreign_keys=ON');self.db.execute('PRAGMA max_page_count=25000')
        self.db.execute('CREATE TABLE IF NOT EXISTS primers (id TEXT PRIMARY KEY,name TEXT,sequence TEXT,labels TEXT,notes TEXT,stock TEXT,updated REAL,UNIQUE(name,sequence))')
        self.db.execute('CREATE INDEX IF NOT EXISTS primer_names ON primers(name)');self.db.execute('CREATE INDEX IF NOT EXISTS primer_sequences ON primers(sequence)');self.db.commit()
    def close(self):self.db.close()
    def update_entry(self,identifier,data):
        e=primer_entry(data)
        with self.db:
            cursor=self.db.execute('UPDATE primers SET name=?,sequence=?,labels=?,notes=?,stock=?,updated=? WHERE id=?',
                (e['name'],e['sequence'],json.dumps(e['labels']),e['notes'],e['stock'],time.time(),identifier))
            if cursor.rowcount!=1:raise ValueError('The selected library primer no longer exists; refresh the library')
    def save_many(self,entries):
        entries=[primer_entry(e) for e in entries]
        if len(entries)>5000:raise ValueError('Import at most 5,000 primers at once')
        with self.db:
            count=self.db.execute('SELECT COUNT(*) FROM primers').fetchone()[0]
            for e in entries:
                existing=self.db.execute('SELECT id FROM primers WHERE name=? AND sequence=?',(e['name'],e['sequence'])).fetchone()
                if not existing:
                    count+=1
                    if count>50000:raise ValueError('Primer library limit is 50,000 entries')
                key=existing['id'] if existing else uuid.uuid4().hex
                self.db.execute('INSERT OR REPLACE INTO primers VALUES (?,?,?,?,?,?,?)',(key,e['name'],e['sequence'],json.dumps(e['labels']),e['notes'],e['stock'],time.time()))
        return len(entries)
    def search(self,query='',label='',limit=500):
        if not isinstance(query,str) or len(query)>500 or not isinstance(label,str) or len(label)>100 or type(limit) is not int or not 1<=limit<=5000:raise ValueError('Invalid primer search')
        pattern='%'+query.replace('!','!!').replace('%','!%').replace('_','!_')+'%'
        rows=self.db.execute("SELECT * FROM primers WHERE (name LIKE ? ESCAPE '!' OR sequence LIKE ? ESCAPE '!' OR notes LIKE ? ESCAPE '!' OR labels LIKE ? ESCAPE '!') AND (?='' OR primer_label(labels,?)) ORDER BY name,id LIMIT ?",(pattern,pattern,pattern,pattern,label,label,limit)).fetchall()
        result=[]
        for r in rows:
            e=dict(r);e['labels']=json.loads(e['labels'])
            if not label or label in e['labels']:result.append(e)
        return result
    def remove(self,ids):
        if len(ids)>5000:raise ValueError('Select at most 5,000 entries')
        with self.db:self.db.executemany('DELETE FROM primers WHERE id=?',[(i,) for i in ids])
    def import_csv(self,path):
        path=Path(path)
        if path.stat().st_size>10000000:raise ValueError('Primer CSV exceeds 10 MB')
        with path.open(encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f);records=[]
            for row in reader:
                normalized={k.strip().lower():v for k,v in row.items() if k}
                records.append(normalized)
                if len(records)>5000:raise ValueError('Import at most 5,000 primers')
        return self.save_many(records)
    def export_csv(self,path,entries):
        from core.protein import _atomic_text
        out=io.StringIO(newline='');writer=csv.writer(out);writer.writerow(['name','sequence','labels','notes','stock'])
        def safe(value):return "'"+value if value.startswith(('=','+','-','@','\t','\r')) else value
        for e in entries:writer.writerow([safe(e['name']),e['sequence'],safe(';'.join(e['labels'])),safe(e['notes']),safe(e['stock'])])
        _atomic_text(path,out.getvalue())


def annotated_primers(document,entries):
    from core.primers import Primer
    from core.sequence import COMPLEMENT
    if len(entries)>100 or len(document)>500000:raise ValueError('Annotate at most 100 library primers on DNA up to 500 kb')
    result=[]
    for data in entries:
        entry=primer_entry(data);dna=entry['sequence']
        if set(dna)-set('ACGT'):continue
        if len(dna)>len(document):continue
        template=Primer(name=entry['name'],sequence=dna,description=entry['notes']);template.compute_tm()
        text=document.seq+(document.seq[:len(dna)-1] if document.is_circular else '')
        for pattern,strand in ((dna,1),(dna.translate(COMPLEMENT)[::-1],-1)):
            position=0
            while (position:=text.find(pattern,position))>=0 and position<len(document):
                p=Primer(name=entry['name'],sequence=dna,start=position,end=position+len(dna),strand=strand,description=entry['notes'],tm=template.tm);result.append(p);position+=1
                if len(result)>1000:raise ValueError('More than 1,000 binding sites; use a narrower selection')
    return result


def preview_library_annotation(document,entries,mode='exact',min_match=12,min_tm=None,allow_mismatch=False):
    """Review full oligos or longest supported 3′ suffixes without guessing tail intent."""
    import math
    from core.primers import Primer,reverse_complement
    from core.hybridization import binding_sites
    from core.workspace_state import reference_hash
    if mode not in ('exact','hybridization'):raise ValueError('Unknown primer-site search mode')
    if type(min_match) is not int or not 8<=min_match<=100:raise ValueError('Use an 8–100 nt minimum annealed segment')
    if type(allow_mismatch) is not bool:raise ValueError('Invalid mismatch option')
    if min_tm is not None and (type(min_tm) not in (int,float) or not math.isfinite(min_tm) or not -50<=min_tm<=100):raise ValueError('Use a finite Tm threshold from −50 to 100 °C')
    if not isinstance(entries,list) or not 1<=len(entries)<=100:raise ValueError('Select 1–100 library primers to preview')
    if not len(document):raise ValueError('Open a nonempty DNA document')
    if mode=='hybridization' and (len(entries)>30 or len(document)>200000):raise ValueError('3′-anchored review supports up to 30 primers on DNA up to 200 kb')
    normalized=[primer_entry(e) for e in entries];candidates=[]
    if mode=='exact':
        for primer in annotated_primers(document,normalized):
            candidates.append((primer,primer.tm))
    else:
        for entry in normalized:
            if set(entry['sequence'])-set('ACGT'):continue
            for start,end,strand,length,tm,kind,mismatches in binding_sites(document.seq,entry['sequence'],document.is_circular,min_match,min_tm,allow_mismatch):
                candidates.append((Primer(name=entry['name'],sequence=entry['sequence'],start=start,end=end,strand=strand,description=entry['notes'],tm=tm if tm is not None else 0),tm))
                if len(candidates)>1000:raise ValueError('More than 1,000 binding sites; increase the match requirement or narrow the primer selection')
    existing={(p.name,p.sequence,p.start,p.end,p.strand) for p in document.primers}
    seen=set(existing);result=[];duplicates=0;found=set()
    n=len(document)
    for primer,tm in candidates:
        if min_tm is not None and (tm is None or tm<min_tm):continue
        found.add((primer.name,primer.sequence))
        key=(primer.name,primer.sequence,primer.start,primer.end,primer.strand)
        if key in seen:duplicates+=1;continue
        seen.add(key)
        length=primer.end-primer.start;prefix=primer.sequence[:-length];annealed=primer.sequence[-length:]
        observed=(document.seq+document.seq if document.is_circular else document.seq)[primer.start:primer.end]
        if primer.strand==-1:observed=reverse_complement(observed)
        mismatches=[len(prefix)+i+1 for i,(a,b) in enumerate(zip(annealed,observed)) if a!=b]
        result.append(dict(primer=primer.to_dict(),tm=tm,annealed_length=length,prefix=prefix,annealed=annealed,
            observed=observed,mismatch_positions=mismatches,checked=not prefix and not mismatches))
    omitted=[]
    for entry in normalized:
        if set(entry['sequence'])-set('ACGT'):reason='Ambiguous bases: library-site annotation requires resolved A/C/G/T'
        elif mode=='exact' and len(entry['sequence'])>n:reason='Primer is longer than the reference molecule'
        elif (entry['name'],entry['sequence']) not in found:
            reason=('No full-length exact binding site; 5′ tails and mismatch sites need the hybridization workflow' if mode=='exact' else 'No supported 3′-anchored binding site for the selected match/mismatch criteria')
            if min_tm is not None:reason+=' meeting the Tm threshold (unavailable estimates are excluded)'
        else:continue
        omitted.append(dict(name=entry['name'],reason=reason))
    return dict(reference_sha256=reference_hash(document.seq),length=n,circular=document.is_circular,sites=result,omitted=omitted,duplicates=duplicates,
        options=dict(mode=mode,min_match=min_match,min_tm=min_tm,allow_mismatch=allow_mismatch))
