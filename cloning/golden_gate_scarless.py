"""Bounded, sequence-preserving PCR preparation for Golden Gate assembly.

Fusion overhangs are windows across the intended junction. Moving that window
changes PCR boundaries and tails, never the intended product sequence. Every
amplicon is digested and ligated by the independent existing cut-site engine.
"""
from dataclasses import dataclass,field
from cloning.gibson import _rc
from cloning.golden_gate import GoldenGateAssembly
from cloning.golden_gate_design import prepare_golden_gate,fidelity_report
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from core.sequence import Sequence


def junction_candidates(left,right,width):
    if width not in (3,4):raise ValueError('Use a supported three- or four-base overhang.')
    if min(len(left),len(right))<width or set(left+right)-set('ACGT'):
        raise ValueError('Junctions require unambiguous DNA on both sides.')
    offsets=sorted(range(width+1),key=lambda k:(abs(2*k-width),k))
    return [(k,(left[-k:] if k else '')+right[:width-k]) for k in offsets]


def choose_junctions(sequences,width,circular,offsets=None):
    count=len(sequences) if circular else len(sequences)-1
    if offsets is not None and len(offsets)!=count:raise ValueError('Specify one overhang position per assembly junction.')
    options=[]
    for i in range(count):
        choices=junction_candidates(sequences[i],sequences[(i+1)%len(sequences)],width)
        fixed=offsets[i] if offsets is not None else None
        if fixed is not None and (type(fixed) is not int or not 0<=fixed<=width):raise ValueError('Invalid overhang position.')
        choices=[(k,s) for k,s in choices if (fixed is None or k==fixed) and s!=_rc(s)]
        if not choices:raise ValueError(f'Junction {i+1} has no non-self-complementary overhang at the requested position.')
        options.append(choices)
    # Small deterministic constraint search; never leave the UI in an unbounded
    # combinatorial search. Scarless design does not invent an empirical score.
    attempts=0
    def search(index,used,chosen):
        nonlocal attempts
        attempts+=1
        if attempts>100_000:raise ValueError('Overhang search limit reached. Fix some junction positions or use fewer fragments.')
        if index==count:return chosen
        for k,s in options[index]:
            if s in used or _rc(s) in used:continue
            found=search(index+1,used|{s},chosen+[(k,s)])
            if found is not None:return found
        return None
    chosen=search(0,set(),[])
    if chosen is None:raise ValueError('No unique, non-complementary scarless overhang set exists at these junctions. Change selections or review junction positions.')
    return chosen


@dataclass
class ScarlessGoldenGatePlan:
    product: Sequence
    sources: list
    prepared: list
    primers: list
    contexts: list
    junctions: list
    trims: list
    enzyme: str
    report: str
    parent_sources: list=field(default_factory=list)
    product_primers: list=field(default_factory=list)
    primer_pairs: list=field(default_factory=list)
    direct_vector: object=None


def plan_scarless(sources,enzyme='BsaI',*,circular=True,offsets=None,
                  target_tm=60,min_anneal=18,max_anneal=30,clamp='GCGC',ligation_data=None,origin=0,direct_vector=None,vector_present=False):
    if any(s.file_metadata.get('strandedness')=='single' for s in sources):raise ValueError('Golden Gate requires double-stranded DNA inputs.')
    if enzyme not in GOLDEN_GATE_ENZYMES:raise ValueError('Choose a supported Golden Gate enzyme.')
    if not 1<=len(sources)<=30 or sum(len(s) for s in sources)>200_000:
        raise ValueError('Use 1–30 fragments and at most 200,000 input bases.')
    if any(len(s)<48 or set(s.seq)-set('ACGT') for s in sources):
        raise ValueError('Scarless PCR preparation requires unambiguous DNA fragments of at least 48 bases.')
    info=GOLDEN_GATE_ENZYMES[enzyme];width=info['overhang'];dna=[s.seq for s in sources]
    if direct_vector is not None:
        if not circular or len(sources)<2:raise ValueError('Direct-vector insertion needs a circular product and at least one insert.')
        if sources[0].seq!=direct_vector.backbone.seq:raise ValueError('Direct vector digest does not match the declared backbone.')
        requested=list(offsets) if offsets is not None else [None]*len(sources)
        if len(requested)!=len(sources):raise ValueError('Specify one overhang position per junction.')
        for index,value in ((0,width),(len(sources)-1,0)):
            if requested[index] is not None and requested[index]!=value:raise ValueError('Vector fusion overhangs are fixed by the direct digest.')
            requested[index]=value
        offsets=requested
    chosen=choose_junctions(dna,width,circular,offsets)
    parts=[];trims=[]
    for i,source in enumerate(sources):
        previous=chosen[(i-1)%len(chosen)] if circular or i else (0,source.seq[:width])
        following=chosen[i] if circular or i<len(sources)-1 else (width,source.seq[-width:])
        start=width-previous[0];end=len(source)-following[0]
        core=source.seq[start:end]
        parts.append((source.name,core,previous[1],following[1]));trims.append((start,end))
    pcr_parts=parts[1:] if direct_vector is not None else parts
    prepared,primers,warnings=prepare_golden_gate(pcr_parts,enzyme,target_tm=target_tm,min_anneal=min_anneal,max_anneal=max_anneal,clamp=clamp)
    pairs=[primers[2*i:2*i+2] for i in range(len(pcr_parts))]
    if direct_vector is not None:
        prepared.insert(0,(sources[0].name,direct_vector.source_representation));pairs.insert(0,[])
        warnings.extend(direct_vector.warnings);warnings.append('Vector digested directly; no vector PCR or vector PCR primers are simulated.')
    # The generic added-base warning is inappropriate here: these bases are
    # literal flanks removed from the PCR core and reconstructed at each fusion.
    warnings=[w for w in warnings if not w.startswith('Fusion overhang bases are added')]
    result=GoldenGateAssembly(enzyme).simulate(prepared,circular=circular)
    if not result.success:raise ValueError('\n'.join(result.issues))
    expected=''.join(dna);rotation=chosen[-1][0] if circular else 0
    searchable=expected+(expected[:len(info['pattern'])-1] if circular else '')
    if info['pattern'] in searchable or _rc(info['pattern']) in searchable:
        raise ValueError(f'The intended product contains a {enzyme} recognition site, including across a fusion or the circular origin. Choose another enzyme or revise the intended DNA.')
    observed=result.assembled_sequence
    restored=observed[rotation:]+observed[:rotation]
    if restored!=expected:raise ValueError('Prepared-fragment ligation did not reproduce the intended DNA. No product was created.')
    if type(origin) is not int or not 0<=origin<len(expected) or origin and not circular:raise ValueError('Invalid circular product origin.')
    product=Sequence(name='Golden_Gate_product',seq=expected[origin:]+expected[:origin],topology='circular' if circular else 'linear')
    from core.cloning_annotations import transfer_segments
    counts=dict(features=0,primers=0,omitted=0,translation_review=0);position=0;boundaries=[];colors=[];product_primers=[]
    for i,source in enumerate(sources):
        destination=(position-origin)%len(product) if circular else position
        current=transfer_segments(source,product,[(0,len(source),destination,1)])
        for key in counts:counts[key]+=current[key]
        if i:boundaries.append((sources[i-1].name,source.name,destination,f'{enzyme} scarless fusion; overhang {chosen[i-1][1]}; {chosen[i-1][0]} bases from the left fragment'))
        has_vector=vector_present or direct_vector is not None
        if not (has_vector and i==0):
            remaining=len(source);cursor=destination
            while remaining:
                size=min(remaining,len(product)-cursor);colors.append(dict(start=cursor,end=cursor+size,strand=0,color=('#df4b4b','#3686d9')[(i-int(has_vector))%2]));remaining-=size;cursor=0
        # Primers retain complete ordered sequences and their exact binding
        # intervals in the original intended fragment, excluding added tails.
        from core.primers import Primer
        for strand,p in zip((1,-1),pairs[i]):
            a=destination+trims[i][0] if strand==1 else destination+trims[i][1]-len(p.annealing_region)
            if circular:a%=len(product)
            product.primers.append(Primer(name=p.name,sequence=p.sequence,start=a,end=a+len(p.annealing_region),strand=strand,tm=p.tm_annealing,description=f'Designed {enzyme} scarless Golden Gate PCR primer'))
            product_primers.append(product.primers[-1])
        position+=len(source)
    if circular:boundaries.append((sources[-1].name,sources[0].name,(-origin)%len(product),f'{enzyme} scarless circular fusion; overhang {chosen[-1][1]}; {chosen[-1][0]} bases from the left fragment'))
    from core.assembly_junctions import attach_junctions
    attach_junctions(product,boundaries)
    from core.chemistry import default_chemistry
    product.chemistry=default_chemistry()
    if direct_vector is None:product.chemistry.update(dam='no',dcm='no',cpg='no')
    else:
        for modification in ('dam','dcm','cpg'):
            if direct_vector.source.chemistry.get(modification)=='no':product.chemistry[modification]='no'
    product.file_metadata['golden_gate_scarless']=dict(version=1,enzyme=enzyme,offsets=[k for k,s in chosen],overhangs=[s for k,s in chosen],verified_product=True,origin=origin,direct_vector=direct_vector is not None,vector_present=vector_present or direct_vector is not None)
    # Use the same validated history-colour schema as other assembly products.
    product.history_colors=colors
    report='\n'.join([f'Golden Gate scarless PCR assembly — {len(product):,} bp {product.topology}',f'Enzyme: {enzyme}',
        'Intended input fragments are retained exactly, in the specified order. Every PCR product was digested and ligated; closing overlap was consumed once.',
        f"Annotations retained: {counts['features']} features, {counts['primers']} source primers; {len(primers)} designed primers.",
        f"Annotation review: {counts['omitted']} interrupted/invalid records omitted; {counts['translation_review']} features require translation-coordinate review.",
        *[f'{sources[i].name} → {sources[(i+1)%len(sources)].name}: {s} ({k} bases from left, {width-k} from right)' for i,(k,s) in enumerate(chosen)],
        *warnings,fidelity_report([s for k,s in chosen],ligation_data),
        'Overhang selection enforces unique non-complementary ends; without measured data it is not empirical fidelity optimization. Reaction yield, buffer compatibility and digestion efficiency are not simulated.'])
    product.comments=report
    contexts=[(name,seq,strand) for name,seq,_,_ in pcr_parts for strand in (1,-1)]
    return ScarlessGoldenGatePlan(product,list(sources),prepared,primers,contexts,chosen,trims,enzyme,report,product_primers=product_primers,primer_pairs=pairs,direct_vector=direct_vector)


def prepared_document(plan,index,*,digested=False):
    if hasattr(plan,'mixed_plan'):
        from cloning.golden_gate_mixed import prepared_document as mixed_document
        return mixed_document(plan.mixed_plan,index,digested=digested)
    from core.cloning_annotations import transfer_segments
    from core.primers import Primer
    if plan.direct_vector is not None and index==0:
        result=(plan.direct_vector.backbone if digested else plan.direct_vector.source).clone()
        result.name+=' digested' if digested else ' input vector'
        return result
    source=plan.sources[index];a,b=plan.trims[index];f,r=plan.primer_pairs[index]
    sequence=plan.prepared[index][1];offset=len(f.overlap_region)-a
    if digested:
        fragment,issues=GoldenGateAssembly(plan.enzyme).process_fragment(source.name,sequence)
        if issues:raise ValueError('\n'.join(issues))
        sequence=fragment.insert;offset=GOLDEN_GATE_ENZYMES[plan.enzyme]['overhang']-a
    model=Sequence(name=source.name+(' digested' if digested else ' PCR'),seq=sequence,topology='linear')
    from core.chemistry import pcr_chemistry
    model.chemistry=pcr_chemistry()
    if digested:
        model.chemistry.update(left_type='unknown',right_type='unknown',left_phosphate='yes',right_phosphate='yes')
        model.file_metadata['golden_gate_digest']=dict(enzyme=plan.enzyme,sequence_convention='Consensus reference includes both fusion overhang windows; not a separately trimmed double-stranded core.')
    transfer_segments(source,model,[(0,len(source),offset,1)])
    if not digested:
        model.primers.extend([Primer(name=f.name,sequence=f.sequence,start=0,end=len(f.sequence),strand=1,tm=f.tm_annealing),
            Primer(name=r.name,sequence=r.sequence,start=len(sequence)-len(r.sequence),end=len(sequence),strand=-1,tm=r.tm_annealing)])
    model.comments=f'Literal {plan.enzyme} '+('digestion product with fusion overhangs.' if digested else 'PCR product, including enzyme sites and 5′ additions.')
    return model


def link_history(plan,product):
    if hasattr(plan,'mixed_plan'):
        from cloning.golden_gate_mixed import link_history as mixed_history
        return mixed_history(plan.mixed_plan,product)
    from core.experiment_history import append_step
    history={'nodes':[],'active':None};parents=[]
    for index,source in enumerate(plan.sources):
        if plan.direct_vector is not None and index==0:
            node=append_step(history,plan.direct_vector.source,'Input circular vector: '+source.name,'source',parents=[])
            digest=append_step(history,prepared_document(plan,index,digested=True),'Digest with '+plan.enzyme+': '+source.name,'preparation',parents=[node['id']])
            parents.append(digest['id']);continue
        parent=plan.parent_sources[index] if index<len(plan.parent_sources) else None
        root=append_step(history,parent,'Input source: '+parent.name,'source',parents=[]) if parent is not None else None
        node=append_step(history,source,('Retained/selected fragment: ' if root else 'Input fragment: ')+source.name,'preparation' if root else 'source',parents=[root['id']] if root else [])
        pcr=append_step(history,prepared_document(plan,index),'PCR: '+source.name,'pcr',parents=[node['id']])
        digest=append_step(history,prepared_document(plan,index,digested=True),'Digest with '+plan.enzyme+': '+source.name,'preparation',parents=[pcr['id']])
        parents.append(digest['id'])
    append_step(history,product,'Golden Gate Assembly','cloning',parents=parents)
    product._saved_provenance=history
    return product
