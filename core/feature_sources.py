"""Read user-local annotated feature libraries without bundling their contents."""
import hashlib
from collections import OrderedDict
from copy import deepcopy
from pathlib import Path
from .feature_library import FeatureLibrary,template_from_feature

# Parsed references are cached in memory only. Reading and hashing the source
# on each request detects changed contents even when file timestamps are reused.
_references=OrderedDict()


def installed_library_path():
    """Compatibility shim: application installations are never searched."""
    return None


def read_feature_reference(path):
    """Import ordinary SnapGene feature records; no executable code is read."""
    from .file_io.snapgene_parser import decode_snapgene
    path=Path(path)
    if path.stat().st_size>16_000_000:raise ValueError('Feature reference exceeds 16 MB')
    with path.open('rb') as stream:raw=stream.read(16_000_001)
    if len(raw)>16_000_000:raise ValueError('Feature reference exceeds 16 MB')
    digest=hashlib.sha256(raw).hexdigest();key=(str(path.resolve()),digest)
    if key in _references:
        templates,report=_references[key];_references.move_to_end(key)
        return FeatureLibrary(templates),deepcopy(report)
    source=decode_snapgene(raw);templates=[];skipped=[]
    if not source.features:raise ValueError('The reference has no readable annotated features')
    for feature in source.features:
        try:
            template=template_from_feature(source,feature,allow_ambiguity=True)
            template['qualifiers'].update(gge_library_source='User-selected reference',gge_library_file=path.name,gge_library_sha256=digest)
            template['notes']+='\nLocal reference: '+path.name+'. Review feature identity and context; this reference is not bundled with Govinde Gene Editor.'
            # Validate a record independently so unsupported entries still
            # have individual explanations; construct the full index once.
            FeatureLibrary([template]);templates.append(template)
        except ValueError as error:skipped.append(dict(name=feature.name,reason=str(error)))
    library=FeatureLibrary(templates)
    report=dict(source_features=len(source.features),loaded_templates=len(library.templates),skipped=skipped,sha256=digest)
    _references[key]=(deepcopy(library.templates),deepcopy(report))
    while len(_references)>2:_references.popitem(last=False)
    return library,report


def available_library(path=None):
    """Independent built-ins by default; merge only an explicitly supplied file."""
    from .common_features import default_library
    path=Path(path) if path is not None else None
    independent=default_library()
    if path is None:return independent,None
    local,report=read_feature_reference(path);seen={(t['type'],t['sequence']) for t in local.templates}
    for template in independent.templates:
        key=(template['type'],template['sequence'])
        if key not in seen:local.add(template);seen.add(key)
    report.update(combined_templates=len(local.templates),path=str(path))
    return local,report
