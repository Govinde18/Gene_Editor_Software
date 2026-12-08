"""Transfer intact annotations through verified retained-DNA mappings."""
from copy import deepcopy


def load_cloning_source(path,parser=None):
    """Read embedded records plus this app's matching primer sidecar, if present."""
    from collections import defaultdict,deque
    from .primers import load_primer_sidecar
    if parser is None:
        from .engine import CoreEngine
        parser=CoreEngine.parse_file
    source=parser(path)
    sidecar,display_matches=load_primer_sidecar(path)
    if not sidecar:return source
    source=deepcopy(source)  # retain saved provenance and other parsed document context
    # An unbound record has no physical site/direction. DNA files can normalize
    # that placeholder strand; it must not invent an extra primer on reopening.
    key=lambda p:(str(p.name),p.sequence.upper(),(p.start,p.end,p.strand) if p.is_bound else None)
    embedded=defaultdict(deque)
    for primer in source.primers:embedded[key(primer)].append(primer)
    for primer in sidecar:
        identity=key(primer)
        if embedded[identity]:
            current=embedded[identity].popleft()
            if display_matches:current.color,current.visible=primer.color,primer.visible
            continue
        if source.hybridization.get('enabled',False):
            from .hybridization import relocate_primer
            relocate_primer(source,primer)
        elif not primer.is_bound:primer.locate(source.seq,source.is_circular)
        source.primers.append(primer)
    return source


def annotation_summary(scopes):
    lines=[]
    for scope,counts in scopes.items():
        lines.append(f"Retained {scope} annotations: {counts['features']} features, {counts['primers']} primers.")
        if counts['omitted']:lines.append(f"{scope.capitalize()}: {counts['omitted']} cut, interrupted or invalid annotations omitted.")
        if counts['translation_review']:lines.append(f"{scope.capitalize()}: {counts['translation_review']} features require translation-coordinate review.")
    return lines


def transfer_segments(source,target,segments,*,issues=None,report_outside=False):
    """Copy intact annotations through verified disjoint source DNA intervals.

    Each segment is (source_start, source_end, target_start, direction). A feature
    part cannot cross a cloning boundary. Explicit joined parts retain their
    coding order, including when a selected donor is reverse complemented.
    """
    from .primers import reverse_complement
    n=len(target);ns=len(source);prepared=[]
    if not n:raise ValueError('Annotation transfer needs a nonempty product.')
    for a,b,destination,direction in segments:
        if any(type(value) is not int for value in (a,b,destination,direction)) or not 0<=a<b<=ns or direction not in (-1,1):
            raise ValueError('Invalid annotation transfer interval.')
        size=b-a
        if target.is_circular:
            if size>2*n:raise ValueError('Annotation mapping exceeds one circular closing overlap.')
            destination%=n;observed=(target.seq*((destination+size+n-1)//n))[destination:destination+size]
        else:
            if not 0<=destination<destination+size<=n:raise ValueError('Annotation mapping is outside the linear product.')
            observed=target.seq[destination:destination+size]
        expected=source.seq[a:b] if direction==1 else reverse_complement(source.seq[a:b])
        if observed.upper()!=expected.upper():raise ValueError('Retained source DNA does not match the proposed annotation mapping.')
        prepared.append((a,b,destination,direction))
    ordered=sorted(prepared)
    if any(first[1]>second[0] for first,second in zip(ordered,ordered[1:])):
        raise ValueError('Source annotation transfer intervals overlap.')
    result=dict(features=0,primers=0,omitted=0,translation_review=0)
    def locate(a,b):
        for lo,hi,destination,direction in prepared:
            if lo<=a<b<=hi:
                first=destination+(a-lo if direction==1 else hi-1-a)
                return (first%n if target.is_circular else first),direction
        return None
    def ranges(first,size,direction,strand):
        if size>n:return None
        lo=first if direction==1 else first-size+1
        if target.is_circular:lo%=n
        end=lo+size
        pieces=[[lo,end]] if end<=n else [[lo,n],[0,end-n]]
        return pieces[::-1] if strand<0 and len(pieces)>1 else pieces
    def union_size(parts):
        total=0;last=-1
        for a,b in sorted(parts):total+=max(0,b-max(a,last));last=max(last,b)
        return total
    def omit(kind,label,overlap=True):
        if overlap or report_outside:
            result['omitted']+=1
            if issues is not None:issues.append(f'{kind} {label}: cut, interrupted or invalid in the retained DNA; omitted.')
    for feature in source.features:
        implicit_wrap=not feature.parts and source.is_circular and feature.start>feature.end
        parts=feature.parts or ([p for p in [[feature.start,ns],[0,feature.end]] if p[0]<p[1]] if implicit_wrap else [[feature.start,feature.end]])
        if implicit_wrap and feature.strand<0:parts=parts[::-1]
        valid=bool(parts) and all(len(p)==2 and all(type(v) is int for v in p) and 0<=p[0]<p[1]<=ns for p in parts)
        overlap=valid and any(a<hi and b>lo for a,b in parts for lo,hi,_,_ in prepared)
        locations=[locate(a,b) for a,b in parts] if valid else []
        if not valid or feature.strand not in (-1,0,1) or any(value is None for value in locations) or len({value[1] for value in locations})!=1:
            omit('Feature',feature.label,overlap or not valid);continue
        direction=locations[0][1];strand=feature.strand*direction;pieces=[]
        connected=True;sign=-1 if feature.strand<0 else 1
        for index in range(len(parts)-1):
            a,b=parts[index];c,d=parts[index+1]
            old_last=a if sign<0 else b-1;old_next=d-1 if sign<0 else c
            expected=old_last+sign
            if source.is_circular:expected%=ns
            if old_next==expected:
                first=locations[index][0];following=locations[index+1][0]
                new_last=first if sign<0 else first+direction*(b-a-1)
                new_next=following+direction*(d-c-1) if sign<0 else following
                expected=new_last+sign*direction
                if target.is_circular:expected%=n;new_next%=n
                if new_next!=expected:connected=False;break
        if not connected:omit('Feature',feature.label);continue
        for (a,b),(first,_) in zip(parts,locations):
            mapped=ranges(first,b-a,direction,strand)
            if mapped is None:break
            pieces.extend(mapped)
        else:
            if union_size(pieces)==union_size(parts):
                new=feature.copy(start=min(a for a,b in pieces),end=max(b for a,b in pieces),parts=pieces if feature.parts or len(pieces)>1 else [],strand=strand)
                changed=direction<0 or any(first!=a for (a,b),(first,_) in zip(parts,locations))
                positional={'anticodon','transl_except','rpt_unit_range','tag_peptide','ribosomal_slippage'}
                special=positional.intersection(new.qualifiers) or 'ribosomal slippage' in str(new.qualifiers.get('exception','')).lower()
                if changed and special:
                    from core.cloning_translation import remap_coding_qualifiers,GENERATED_REVIEW
                    if not new.qualifiers.get('gge_translation_review'):new.qualifiers['gge_translation_review']=GENERATED_REVIEW
                    if not (implicit_wrap and feature.strand<0):
                        try:
                            new,notice=remap_coding_qualifiers(source,target,feature,new,prepared)
                            if issues is not None:issues.append(f'Annotation {feature.label}: {notice}')
                        except (ValueError,TypeError,IndexError,OverflowError) as error:
                            if not feature.qualifiers.get('gge_translation_review'):new.qualifiers['gge_translation_review']=GENERATED_REVIEW+' '+str(error)[:500]
                            if issues is not None:issues.append(f'Annotation {feature.label}: positional translation coordinates require review ({error}).')
                if implicit_wrap and feature.strand<0 and not feature.qualifiers.get('gge_translation_review'):new.qualifiers['gge_translation_review']='Implicit reverse-origin coding order requires review; explicit mapped segments are retained.'
                if new.qualifiers.get('gge_translation_review'):
                    result['translation_review']+=1
                    if issues is not None:issues.append(f'Annotation {feature.label}: review positional translation qualifiers before translation.')
                target.features.append(new);result['features']+=1;continue
        omit('Feature',feature.label)
    for primer in source.primers:
        if not primer.is_bound:continue
        span=primer.end-primer.start
        if not 0<=primer.start<ns or not 0<span<=min(ns,n) or primer.strand not in (-1,1) or (primer.end>ns and not source.is_circular):
            omit('Primer',primer.name);continue
        parts=[[primer.start,min(primer.end,ns)]]+([[0,primer.end-ns]] if primer.end>ns else [])
        locations=[locate(a,b) for a,b in parts]
        if any(value is None for value in locations) or len({value[1] for value in locations})!=1:
            overlap=any(a<hi and b>lo for a,b in parts for lo,hi,_,_ in prepared)
            omit('Primer',primer.name,overlap);continue
        direction=locations[0][1];contiguous=True
        for index in range(len(parts)-1):
            expected=locations[index][0]+direction*(parts[index][1]-parts[index][0])
            if target.is_circular:expected%=n
            if expected!=locations[index+1][0]:contiguous=False;break
        if not contiguous:omit('Primer',primer.name);continue
        first=locations[0][0];start=first if direction==1 else first-span+1
        if target.is_circular:start%=n
        new=deepcopy(primer);new.start=start;new.end=start+span;new.strand=primer.strand*direction
        target.primers.append(new);result['primers']+=1
    return result


def transfer_interval(source,target,source_start,source_end,target_start):
    """Forward-interval compatibility wrapper used by Golden Gate mapping."""
    return transfer_segments(source,target,[(source_start,source_end,target_start,1)])


def transfer_golden_gate(result, product, sources, *, pcr=False, terminal_overhangs=False):
    """Use simulator row identities and cut coordinates, including reordered inputs."""
    if not result.success or product.seq!=result.assembled_sequence:
        raise ValueError('Annotation transfer requires the unchanged successful Golden Gate product.')
    identities=[fragment.source_index for fragment in result.fragments]
    if len(set(identities))!=len(identities) or any(type(index) is not int or not 0<=index<len(sources) for index in identities):
        raise ValueError('Golden Gate input-row identities are missing or inconsistent.')
    total=dict(features=0,primers=0,omitted=0,translation_review=0);offset=0
    for index,fragment in enumerate(result.fragments):
        width=len(fragment.overhang_5p);start=0 if index==0 else offset-width
        source=sources[fragment.source_index]
        if source is not None:
            if pcr:
                a,b=0,len(source);destination=start+(0 if terminal_overhangs else width)
            else:
                a=next(site.position for site in fragment.cut_sites if site.strand==1)
                b=next(site.position for site in fragment.cut_sites if site.strand==-1);destination=start
            counts=transfer_interval(source,product,a,b,destination)
            for key in total:total[key]+=counts[key]
        offset=start+len(fragment.insert)
    return total
