"""Copy installed dependency license notices, without installer/user-path metadata."""
import importlib.metadata,json,sys
import shutil
from pathlib import Path

PACKAGES=('PySide6','PySide6_Essentials','PySide6_Addons','shiboken6','biopython','primer3-py','ViennaRNA','numpy','rapidfuzz','pyinstaller')


def collect_notices(destination,exclude=()):
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=True);inventory=[]
    for name in PACKAGES:
        if name in exclude:continue
        try:distribution=importlib.metadata.distribution(name)
        except importlib.metadata.PackageNotFoundError:
            vendor=Path(__file__).resolve().parents[1]/'third_party/python'
            normalize=lambda s:s.casefold().replace('_','-')
            matches=[d for d in importlib.metadata.distributions(path=[str(vendor)]) if normalize(d.metadata['Name'])==normalize(name)]
            if len(matches)!=1:raise
            distribution=matches[0]
        folder=destination/(name+'-'+distribution.version);copied=[]
        for entry in distribution.files or []:
            relative=Path(str(entry))
            label=relative.name.lower()
            if relative.is_absolute() or '..' in relative.parts or not (label.startswith(('license','copying','copyright','notice','gpl-','lgpl-')) or 'licenses' in {part.lower() for part in relative.parts}):continue
            source=Path(distribution.locate_file(entry))
            if not source.is_file() or source.stat().st_size>2_000_000:continue
            target=folder/relative;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(source.read_bytes());copied.append(relative.as_posix())
        inventory.append(dict(name=name,version=distribution.version,notices=copied))
    python_license=Path(sys.base_prefix)/'LICENSE.txt'
    if python_license.is_file():
        target=destination/'Python'/python_license.name;target.parent.mkdir(exist_ok=True);shutil.copyfile(python_license,target)
        inventory.append(dict(name='Python',version=sys.version.split()[0],notices=['Python/LICENSE.txt']))
    (destination/'inventory.json').write_text(json.dumps(inventory,indent=2),encoding='utf-8')
    extra=Path(__file__).resolve().parents[1]/'third_party/notices/open-source-license-texts'
    if extra.is_dir():shutil.copytree(extra,destination/'open-source-license-texts',dirs_exist_ok=True)
    return inventory
