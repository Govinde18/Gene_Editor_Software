"""Fetch pinned upstream tools into the workspace; never install system-wide."""
from pathlib import Path
import urllib.request,json,hashlib,zipfile,io
ROOT=Path(__file__).resolve().parents[1]/'third_party'
ROOT.mkdir(exist_ok=True)
receipt=ROOT/'manifest.json'
if not receipt.is_file():raise ValueError('Pinned third_party/manifest.json is required before downloading engines')
expected={entry['name']:entry for entry in json.loads(receipt.read_text(encoding='utf-8'))}
targets=[('muscle','https://github.com/rcedgar/muscle/releases/download/v5.3/muscle-win64.v5.3.exe','muscle.exe'),
 ('mafft','https://mafft.ddbj.nig.ac.jp/alignment/software/mafft-7.526-win64-signed.zip','package.zip')]
manifest=[]
for name,url,filename in targets:
    folder=ROOT/name;folder.mkdir(exist_ok=True)
    response=urllib.request.urlopen(url,timeout=90);data=response.read(100_000_001)
    if len(data)>100_000_000:raise ValueError('Tool download exceeds 100 MB')
    pin=expected.get(name,{})
    if pin.get('url')!=url or pin.get('sha256')!=hashlib.sha256(data).hexdigest():raise ValueError('Downloaded engine differs from the pinned source receipt: '+name)
    if filename.endswith('.zip'):
        archive=zipfile.ZipFile(io.BytesIO(data))
        if sum(i.file_size for i in archive.infolist())>250_000_000:raise ValueError('Tool archive exceeds 250 MB')
        for entry in archive.infolist():
            destination=(folder/entry.filename).resolve()
            if not destination.is_relative_to(folder.resolve()):raise ValueError('Unsafe tool archive path')
        archive.extractall(folder)
    else:(folder/filename).write_bytes(data)
    manifest.append(dict(name=name,url=url,sha256=hashlib.sha256(data).hexdigest(),bytes=len(data)))
    print(name,len(data),manifest[-1]['sha256'],flush=True)
license_url='https://raw.githubusercontent.com/rcedgar/muscle/v5.3/LICENSE'
(ROOT/'muscle/LICENSE').write_bytes(urllib.request.urlopen(license_url,timeout=30).read(1_000_000))
(ROOT/'manifest.json').write_text(json.dumps(manifest,indent=2))
