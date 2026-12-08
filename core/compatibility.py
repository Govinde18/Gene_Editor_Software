"""Archive opaque source data without applying stale positional metadata."""
import base64,hashlib,json,zlib


def content_fingerprint(seq,ignore_primers=False):
    keys=('name','seq','topology','description','comments','source','features','primers','chemistry')
    data=seq.to_dict()
    data['primers']=[] if ignore_primers else [{k:v for k,v in primer.items() if k!='tm'} for primer in data['primers']]
    selected={k:data[k] for k in keys}
    if 'strandedness' in seq.file_metadata:selected['strandedness']=seq.file_metadata['strandedness']
    return hashlib.sha256(json.dumps(selected,sort_keys=True,separators=(',',':')).encode()).hexdigest()


def archive_snapgene(seq,data,types):
    if len(data)>20_000_000:raise ValueError('SnapGene source exceeds 20 MB archive limit')
    seq.file_metadata['snapgene_original']=dict(data=base64.b64encode(zlib.compress(data)).decode(),sha256=hashlib.sha256(data).hexdigest(),
        fingerprint=content_fingerprint(seq),packet_types=types)


def unchanged_snapgene(seq):
    original=seq.file_metadata.get('snapgene_original')
    if not original or original.get('fingerprint')!=content_fingerprint(seq):return None
    decoder=zlib.decompressobj()
    data=decoder.decompress(base64.b64decode(original['data'],validate=True),20_000_001)
    if len(data)>20_000_000 or not decoder.eof or decoder.unused_data or hashlib.sha256(data).hexdigest()!=original.get('sha256'):
        raise ValueError('Archived SnapGene data is invalid')
    return data


def validate_metadata(value):
    if not isinstance(value,dict) or len(json.dumps(value,allow_nan=False))>28_000_000:raise ValueError('Invalid or oversized source metadata archive')
    return value
