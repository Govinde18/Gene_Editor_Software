"""Bounded linked construct snapshots; no pickled executable undo commands."""
import base64,hashlib,json,time,uuid,zlib

MAX_SNAPSHOT=5_000_000


def pack_snapshot(sequence):
    data=sequence.to_dict();data.pop("workspace",None)
    raw=json.dumps(data,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
    if len(raw)>MAX_SNAPSHOT:raise ValueError("Construct snapshot exceeds 5 MB")
    return dict(sha256=hashlib.sha256(raw).hexdigest(),data=base64.b64encode(zlib.compress(raw)).decode())


def unpack_snapshot(snapshot):
    from core.sequence import Sequence
    if not isinstance(snapshot,dict) or len(snapshot.get("data",""))>8_000_000:raise ValueError("Invalid history snapshot")
    compressed=base64.b64decode(snapshot["data"],validate=True)
    decoder=zlib.decompressobj();raw=decoder.decompress(compressed,MAX_SNAPSHOT+1)
    if len(raw)>MAX_SNAPSHOT or not decoder.eof or decoder.unused_data:raise ValueError("Invalid/oversized history snapshot")
    if hashlib.sha256(raw).hexdigest()!=snapshot.get("sha256"):raise ValueError("History snapshot checksum mismatch")
    result=Sequence.from_dict(json.loads(raw))
    from core.sequence import normalize_dna
    if not isinstance(result.seq,str):raise ValueError('Invalid history sequence')
    normalized=normalize_dna(result.seq)
    if normalized!=result.seq.upper():raise ValueError('History sequence contains embedded whitespace')
    result.seq=normalized
    return result


def validate_history(value):
    if not isinstance(value,dict) or not isinstance(value.get("nodes",[]),list) or len(value.get("nodes",[]))>200:raise ValueError("Invalid construct history")
    if len(json.dumps(value,allow_nan=False))>12_000_000:raise ValueError("Construct history exceeds 12 MB")
    nodes=value.get("nodes",[]);ids=set()
    for n in nodes:
        if not isinstance(n,dict) or not isinstance(n.get("id"),str) or n["id"] in ids or len(n["id"])>80:raise ValueError("Invalid history identifier")
        if not isinstance(n.get("parents"),list) or len(n["parents"])>20 or any(p not in ids for p in n["parents"]):raise ValueError("History parents must refer to earlier steps")
        if not isinstance(n.get("label"),str) or len(n["label"])>2000 or type(n.get("length")) is not int or n["length"]<0:raise ValueError("Invalid history step")
        if n.get("snapshot") is not None:unpack_snapshot(n["snapshot"])
        ids.add(n["id"])
    if value.get("active") is not None and value["active"] not in ids:raise ValueError("Invalid active history step")
    return value


def append_step(history,sequence,label,kind="edit",parents=None):
    nodes=history.setdefault("nodes",[])
    if len(nodes)>=200:
        history["limit_warning"]="200 linked steps retained; create a new history collection to record more steps."
        return None
    parent=history.get("active")
    try:snapshot=pack_snapshot(sequence)
    except ValueError:snapshot=None
    node=dict(id=uuid.uuid4().hex,parents=parents if parents is not None else ([parent] if parent else []),label=str(label)[:2000],
              kind=kind,timestamp=time.time(),name=sequence.name,length=len(sequence),snapshot=snapshot)
    nodes.append(node);history["active"]=node["id"]
    # Keep graph labels/edges while retiring oldest restorable states.
    size=sum(len(n.get("snapshot",{}).get("data","")) if n.get("snapshot") else 0 for n in nodes)
    for n in nodes[:-1]:
        if size<=10_000_000:break
        if n.get("snapshot"):size-=len(n["snapshot"]["data"]);n["snapshot"]=None
    return node


def link_product(core,product,label,fragments=(),use_vector=True,kind='cloning'):
    from copy import deepcopy
    from core.sequence import Sequence
    history=deepcopy(core.experiment_history) if core is not None and use_vector else {'nodes':[],'active':None}
    if len(history.get('nodes',[]))>175:
        history={'nodes':[],'active':None}
        product.comments+='\nEarlier ancestry remains in the source document; this product starts a bounded source-snapshot history.'
    parents=[]
    if use_vector and core is not None and core.sequence is not None:
        if not history.get('nodes'):append_step(history,core.sequence,'Input construct: '+core.sequence.name,'source',parents=[])
        if history.get('active'):parents.append(history['active'])
    for name,bases in fragments:
        node=append_step(history,Sequence(name=name,seq=bases,topology='linear'),'Input fragment: '+name,'source',parents=[])
        if node:parents.append(node['id'])
    append_step(history,product,label,kind,parents=parents)
    product._saved_provenance=history
    return product
