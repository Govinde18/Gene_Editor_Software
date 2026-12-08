"""Re-express a molecule without changing feature coding DNA or ordered oligos."""
from core.sequence import COMPLEMENT

POSITIONAL_QUALIFIERS={"anticodon","transl_except","rpt_unit_range","tag_peptide"}


def _parts(feature,length,circular):
    if feature.parts:return [list(part) for part in feature.parts]
    if circular and feature.start>feature.end:
        return [part for part in ([feature.start,length],[0,feature.end]) if part[0]<part[1]]
    return [[feature.start,feature.end]]


def orient_sequence(source,operation,origin=0):
    n=len(source)
    if not n:raise ValueError("Open a nonempty DNA document first.")
    if operation not in ("reverse_complement","rotate_origin"):raise ValueError("Unknown sequence orientation operation.")
    if operation=="rotate_origin":
        if not source.is_circular:raise ValueError("Changing the sequence start requires circular DNA.")
        if type(origin) is not int or not 0<=origin<n:raise ValueError("Choose an existing base as the new sequence start.")
    noop=operation=='rotate_origin' and origin==0
    for feature in source.features:
        for qualifier in POSITIONAL_QUALIFIERS:
            if not noop and qualifier!='transl_except' and qualifier in feature.qualifiers:
                raise ValueError(f"Cannot remap positional qualifier '{qualifier}' in feature '{feature.label}'.")
        if feature.strand not in (-1,0,1):raise ValueError("Unsupported feature strand.")
        for part in _parts(feature,n,source.is_circular):
            if len(part)!=2 or any(type(value) is not int for value in part) or not 0<=part[0]<part[1]<=n:
                raise ValueError(f"Invalid coordinates in feature '{feature.label}'.")
    for primer in source.primers:
        if primer.is_bound and (not 0<=primer.start<n or primer.end-primer.start>n or
                (primer.end>n and not source.is_circular) or primer.strand not in (-1,1)):
            raise ValueError(f"Invalid binding coordinates for primer '{primer.name}'.")
    result=source.clone()
    if noop:
        result._orientation_summary=dict(verified_coding_features=0,review_coding_features=sum(bool(f.qualifiers.get('gge_translation_review')) for f in result.features))
        return result
    result.workspace={}
    if result.file_metadata.get('insdc'):result.file_metadata['insdc']['locations_invalidated']=True
    if result.file_metadata.get('source_quality'):result.file_metadata['source_quality']['invalidated_by_orientation']=True

    def rotated(a,b):
        start=(a-origin)%n;end=start+b-a
        return [[start,end]] if end<=n else [[start,n],[0,end-n]]

    reverse=operation=="reverse_complement"
    if reverse and result.chemistry:
        for field in ("phosphate","type","overhang"):
            result.chemistry["left_"+field],result.chemistry["right_"+field]=result.chemistry.get("right_"+field,""),result.chemistry.get("left_"+field,"")
    result.seq=source.seq.translate(COMPLEMENT)[::-1] if reverse else source.seq[origin:]+source.seq[:origin]
    segments=[(0,n,0,-1)] if reverse else [(origin,n,0,1),(0,origin,n-origin,1)]
    verified=0
    for index,(old,new) in enumerate(zip(source.features,result.features)):
        mapped=[]
        for a,b in _parts(old,n,source.is_circular):
            pieces=[[n-b,n-a]] if reverse else rotated(a,b)
            # Split each old segment in its transcription direction; retain segment order.
            if not reverse and old.strand<0:pieces.reverse()
            mapped.extend(pieces)
        new.start=min(a for a,b in mapped);new.end=max(b for a,b in mapped)
        new.parts=mapped if old.parts or len(mapped)>1 else []
        if reverse:new.strand=-old.strand
        slippage='ribosomal_slippage' in old.qualifiers or 'ribosomal slippage' in str(old.qualifiers.get('exception','')).lower()
        if 'transl_except' in old.qualifiers or (slippage and old.parts and not old.qualifiers.get('gge_translation_review')):
            from core.cloning_translation import remap_coding_qualifiers
            try:
                replacement,notice=remap_coding_qualifiers(source,result,old,new,segments,context='DNA orientation')
                result.features[index]=replacement;verified+=1
            except (ValueError,TypeError,IndexError,OverflowError) as error:
                if 'transl_except' in old.qualifiers:raise ValueError(f"Cannot remap transl_except in feature '{old.label}': {error}") from error
                # A boolean slippage flag carries no embedded coordinates. Keep
                # its prior behaviour, with an explicit review if it cannot verify.
                new.qualifiers['gge_translation_review']='Orientation retained joined coding coordinates; review programmed translation: '+str(error)[:500]
    for old,new in zip(source.primers,result.primers):
        if not old.is_bound:continue
        size=old.end-old.start
        new.start=((n-old.end)%n if source.is_circular else n-old.end) if reverse else (old.start-origin)%n
        new.end=new.start+size
        if reverse:new.strand=-old.strand
        # Oligos remain their original ordered 5′→3′ sequence.
    from core.display_annotations import validate_regions
    for key in ("dna_colors","history_colors"):
        regions=validate_regions(getattr(source,key),n);mapped=[]
        for region in regions:
            parts=[[n-region["end"],n-region["start"]]] if reverse else rotated(region["start"],region["end"])
            for a,b in parts:
                mapped.append(dict(region,start=a,end=b,strand=-region["strand"] if reverse else region["strand"]))
        setattr(result,key,mapped)
    result._orientation_summary=dict(verified_coding_features=verified,review_coding_features=sum(bool(f.qualifiers.get('gge_translation_review')) for f in result.features))
    return result
