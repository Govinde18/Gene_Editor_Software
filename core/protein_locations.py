"""Exact protein-domain segments and coordinate-safe imported uncertainty."""
import hashlib,json,re
from Bio.SeqFeature import SimpleLocation,CompoundLocation,Location


def feature_parts(feature):
    return feature.get('parts') or [[feature['start'],feature['end']]]


def validate_feature_parts(feature,length):
    if 'parts' in feature and not isinstance(feature['parts'],list):raise ValueError('Protein feature segments must be a list')
    parts=feature_parts(feature)
    if not isinstance(parts,list) or not 1<=len(parts)<=100:
        raise ValueError('Use 1–100 protein feature segments')
    if any(not isinstance(p,list) or len(p)!=2 or any(type(v) is not int for v in p) or not 0<=p[0]<p[1]<=length for p in parts):
        raise ValueError('Protein segments must be nonempty residue ranges within the sequence')
    ordered=sorted(parts)
    if any(a[1]>b[0] for a,b in zip(ordered,ordered[1:])):
        raise ValueError('Protein feature segments must not overlap')
    if min(p[0] for p in parts)!=feature['start'] or max(p[1] for p in parts)!=feature['end']:
        raise ValueError('Protein feature bounds must enclose exactly its segments')
    if feature.get('location_operator','join') not in ('join','order'):
        raise ValueError('Unsupported protein location operator')
    archive=feature.get('source_location')
    if archive is not None:
        if not isinstance(archive,dict) or not isinstance(archive.get('text'),str) or len(archive['text'])>5000 or not isinstance(archive.get('key'),str) or len(archive['key'])>5000 or not isinstance(archive.get('sequence_sha256'),str) or not re.fullmatch('[0-9a-f]{64}',archive['sequence_sha256']):
            raise ValueError('Invalid imported protein location metadata')
        try:
            location=Location.fromstring(archive['text'],length)
            if location is None or any(p.ref or p.strand==-1 for p in location.parts):raise ValueError('Unsupported protein location')
            if any(not 0<=int(p.start)<int(p.end)<=length for p in location.parts):raise ValueError('Invalid protein location bounds')
        except (ValueError,TypeError,AttributeError,IndexError) as exc:raise ValueError('Invalid imported protein location expression') from exc


def location_key(feature):
    return json.dumps([feature_parts(feature),feature.get('location_operator','join')],separators=(',',':'))


def source_location(feature,sequence):
    archive=feature.get('source_location')
    if archive and archive.get('key')==location_key(feature) and archive.get('sequence_sha256')==hashlib.sha256(sequence.encode()).hexdigest():
        try:location=Location.fromstring(archive['text'],len(sequence))
        except (ValueError,TypeError,AttributeError,IndexError):return None
        if location is not None and [[int(p.start),int(p.end)] for p in location.parts]==feature_parts(feature):
            return location
    return None


def biopython_location(feature,sequence):
    location=source_location(feature,sequence)
    if location is not None:return location
    parts=[SimpleLocation(a,b) for a,b in feature_parts(feature)]
    return CompoundLocation(parts,operator=feature.get('location_operator','join')) if len(parts)>1 else parts[0]


def location_text(feature,sequence=None):
    if sequence is not None:
        original=source_location(feature,sequence)
        if original is not None:
            from Bio.SeqIO.InsdcIO import _insdc_location_string
            return _insdc_location_string(original,len(sequence))
    segments=[f'{a+1}–{b}' for a,b in feature_parts(feature)]
    return feature.get('location_operator','join')+'('+', '.join(segments)+')' if len(segments)>1 else segments[0]


def parse_segments(text,length):
    parts=[]
    for item in text.split(';'):
        match=re.fullmatch(r'\s*(\d+)\s*(?:\.\.|[-–])\s*(\d+)\s*',item)
        if not match:raise ValueError('Enter residue segments as 11–20; 41–50 (1-based inclusive)')
        parts.append([int(match[1])-1,int(match[2])])
    feature=dict(start=min(p[0] for p in parts),end=max(p[1] for p in parts),parts=parts)
    validate_feature_parts(feature,length)
    return parts
