"""Bounded INSDC metadata preservation with coordinate-safe location restoration."""
import base64
import hashlib
import json
import zlib
from Bio.SeqFeature import Location, Reference
from core.compatibility import content_fingerprint


def feature_key(feature):
    return json.dumps([feature.name, feature.type, feature.start, feature.end,
                       feature.strand, feature.parts], separators=(',', ':'))


def capture(record, sequence):
    # JSON retains only portable annotation values; references need a structured form.
    annotations = {}
    for key, value in record.annotations.items():
        if key == 'references':
            continue
        try:
            json.dumps(value, allow_nan=False)
        except (TypeError, ValueError):
            continue
        annotations[key] = value
    references = []
    for ref in record.annotations.get('references', []):
        from Bio.SeqIO.InsdcIO import _insdc_location_string
        values={key: getattr(ref, key, '') for key in
                ('authors', 'consrtm', 'title', 'journal', 'medline_id', 'pubmed_id', 'comment')}
        values['locations']=[_insdc_location_string(loc,len(sequence)) for loc in ref.location]
        references.append(values)
    locations = []
    features = [f for f in record.features if f.location is not None]
    for original, converted in zip(features, sequence.features):
        # INSDC writer knows how to encode fuzzy positions and mixed-strand joins.
        from Bio.SeqIO.InsdcIO import _insdc_location_string
        locations.append(dict(key=feature_key(converted),
                              location=_insdc_location_string(original.location, len(sequence))))
    sequence.file_metadata['insdc'] = dict(id=record.id, name=record.name,
        imported_name=sequence.name, dbxrefs=record.dbxrefs, annotations=annotations,
        references=references, locations=locations,
        sequence_sha256=hashlib.sha256(sequence.seq.encode()).hexdigest())


def restore(record, sequence):
    metadata = sequence.file_metadata.get('insdc', {})
    record.annotations.update(metadata.get('annotations', {}))
    record.dbxrefs = list(metadata.get('dbxrefs', []))
    if sequence.name == metadata.get('imported_name'):
        record.id = metadata.get('id', record.id)
        record.name = metadata.get('name', record.name)
    refs = []
    for values in metadata.get('references', []):
        ref = Reference()
        for key in ('authors', 'consrtm', 'title', 'journal', 'medline_id', 'pubmed_id', 'comment'):
            setattr(ref, key, values.get(key, ''))
        if not metadata.get('locations_invalidated') and metadata.get('sequence_sha256')==hashlib.sha256(sequence.seq.encode()).hexdigest():
            ref.location=[Location.fromstring(text,len(sequence),circular=sequence.is_circular) for text in values.get('locations',[])]
        refs.append(ref)
    if refs:
        record.annotations['references'] = refs
    # Never reapply archived coordinates after bases/orientation changed.
    if metadata.get('locations_invalidated') or metadata.get('sequence_sha256') != hashlib.sha256(sequence.seq.encode()).hexdigest():
        return
    entries = metadata.get('locations', [])
    keys = [e['key'] for e in entries]
    current = [feature_key(f) for f in sequence.features]
    for feature, converted, key in zip(sequence.features, record.features, current):
        if keys.count(key) == 1 and current.count(key) == 1:
            location = Location.fromstring(entries[keys.index(key)]['location'], len(sequence),
                                           circular=sequence.is_circular)
            if location is not None:
                converted.location = location


def archive_text(sequence, text):
    data = text.encode('utf-8')
    if len(data) > 10_000_000:
        raise ValueError('GenBank source exceeds 10 MB archive limit')
    sequence.file_metadata['genbank_original'] = dict(
        data=base64.b64encode(zlib.compress(data)).decode(),
        sha256=hashlib.sha256(data).hexdigest(), fingerprint=content_fingerprint(sequence))


def original_text(sequence):
    archive = sequence.file_metadata.get('genbank_original')
    if not archive or archive.get('fingerprint') != content_fingerprint(sequence):
        return None
    decoder = zlib.decompressobj()
    data = decoder.decompress(base64.b64decode(archive['data'], validate=True), 10_000_001)
    if len(data) > 10_000_000 or not decoder.eof or decoder.unused_data or hashlib.sha256(data).hexdigest() != archive.get('sha256'):
        raise ValueError('Invalid archived GenBank data')
    return data.decode('utf-8')
