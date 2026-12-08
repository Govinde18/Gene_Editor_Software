"""Reviewable exact library detection across bounded independent documents."""
from core.sequence import Sequence
from core.feature_library import FeatureLibrary


def detect_documents(documents,templates,protein=False):
    if not isinstance(documents,list) or not 1<=len(documents)<=20 or sum(len(d.get('seq','')) for d in documents)>2_000_000:
        raise ValueError('Choose up to 20 DNA documents / 2 million total bases')
    library=FeatureLibrary(templates)
    result=[];total=0
    for document in documents:
        sequence=Sequence.from_dict(document)
        found=library.detect(sequence,protein=protein)
        if len(found)>2000:raise ValueError('Too many feature matches; use a narrower library')
        total+=len(found)
        if total>5000:raise ValueError('More than 5,000 proposed annotations; select fewer documents for review')
        result.append(dict(name=sequence.name,features=[f.to_dict() for f in found]))
    return dict(documents=result)
