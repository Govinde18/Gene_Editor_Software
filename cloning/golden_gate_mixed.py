"""Exact end-based assembly of independently PCR-prepared or digested DNA.

PCR template bases are retained; fusion overhangs may add bases. This differs
from moving scarless windows through a desired concatenation. Every prepared
molecule is digested and its literal terminal sequence is joined once.
"""
from dataclasses import dataclass,field
from copy import deepcopy
from core.sequence import Sequence,normalize_dna
from core.cloning_annotations import transfer_segments
from core.chemistry import default_chemistry,pcr_chemistry,site_status
from cloning.golden_gate import GoldenGateAssembly,_rc
from cloning.golden_gate_design import prepare_golden_gate,fidelity_report
from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
from cloning.golden_gate_scarless import junction_candidates

@dataclass
class MixedComponent:
    source: Sequence
    preparation: str='pcr'
    vector: bool=False
    parent_source: Sequence=None
    selection: str=''

@dataclass
class MixedPlan:
    product: Sequence
    components: list
    prepared: list
    digested: list
    primers: list
    primer_pairs: list
    contexts: list
    overhangs: list
    fixed: list
    enzyme: str
    report: str
    source_segments: list
    warnings: list=field(default_factory=list)
    product_primers: list=field(default_factory=list)

def inspect_direct(source,enzyme):
    if source.file_metadata.get('strandedness')=='single':raise ValueError('Golden Gate digestion requires double-stranded DNA.')
    state,note=site_status(enzyme,source.chemistry)
    if state=='blocked':raise ValueError(note)
    warnings=[note] if state=='unknown' else []
    if source.is_circular:
        from cloning.golden_gate_vector_digest import digest_vector
        digest=digest_vector(source,enzyme);offset=0;segments=[]
        for a,b in digest.retained_ranges:segments.append((a,b,offset,1));offset+=b-a
        representation=digest.source_representation
    else:
        representation=source.seq;fragment,issues=GoldenGateAssembly(enzyme).process_fragment(source.name,representation)
        if issues:raise ValueError('; '.join(issues))
        a=next(s.position for s in fragment.cut_sites if s.strand==1);b=next(s.position for s in fragment.cut_sites if s.strand==-1)
        segments=[(a,b,0,1)]
    fragment,issues=GoldenGateAssembly(enzyme).process_fragment(source.name,representation)
    if issues or len(fragment.insert)<2*GOLDEN_GATE_ENZYMES[enzyme]['overhang']+1:raise ValueError('Direct fragment must retain DNA between both fusion overhangs.')
    if ''.join(source.seq[a:b] for a,b,_,_ in segments)!=fragment.insert:raise ValueError('Direct digestion failed the source-coordinate check.')
    return representation,fragment,segments,warnings

def resolve_fusions(components,direct,enzyme,circular,requested=None):
    width=GOLDEN_GATE_ENZYMES[enzyme]['overhang'];count=len(components) if circular else len(components)-1
    if requested is not None and len(requested)!=count:raise ValueError('Specify one fusion overhang per junction.')
    choices=[];fixed=[]
    for i in range(count):
        j=(i+1)%len(components);left=direct[i][1].overhang_3p if direct[i] else None;right=direct[j][1].overhang_5p if direct[j] else None
        if left and right and left!=right:raise ValueError(f'{components[i].source.name} → {components[j].source.name}: existing digest overhangs do not match. Change fragment order or use PCR preparation.')
        required=left or right;value=(requested[i] or '').strip().upper() if requested is not None else ''
        if value and (len(value)!=width or set(value)-set('ACGT')):raise ValueError(f'Fusion {i+1} requires {width} unambiguous bases.')
        if required and value and required!=value:raise ValueError('An existing digest fixes this fusion overhang. Prepare the affected fragment by PCR to change it.')
        fixed.append(bool(required))
        if required or value:options=[required or value]
        else:options=[s for _,s in junction_candidates(components[i].source.seq,components[j].source.seq,width)]
        options=list(dict.fromkeys(s for s in options if s!=_rc(s)))
        if not options:raise ValueError(f'Fusion {i+1} has no non-self-complementary overhang.')
        choices.append(options)
    attempts=0
    def search(index,used,result):
        nonlocal attempts
        attempts+=1
        if attempts>100000:raise ValueError('Overhang search limit reached; specify junction overhangs explicitly.')
        if index==len(choices):return result
        for value in choices[index]:
            if value in used or _rc(value) in used:continue
            found=search(index+1,used|{value},result+[value])
            if found is not None:return found
        return None
    fusions=search(0,set(),[])
    if fusions is None:raise ValueError('No unique, non-complementary fusion set exists. Review the existing ends and PCR junction overhangs.')
    return fusions,fixed

def plan_mixed(components,enzyme='BsaI',*,circular=True,overhangs=None,target_tm=60,min_anneal=18,max_anneal=30,clamp='GCGC',ligation_data=None,origin=0):
    components=list(components)
    if enzyme not in GOLDEN_GATE_ENZYMES:raise ValueError('Choose a supported Type IIS enzyme.')
    if not 1<=len(components)<=30 or sum(len(c.source) for c in components)>200000:raise ValueError('Use 1–30 components and at most 200,000 input bases.')
    if not circular and len(components)<2:raise ValueError('Linear assembly requires at least two components.')
    if type(origin) is not int or origin<0 or not circular and origin:raise ValueError('Origin rotation applies only to circular products.')
    if any(c.preparation not in ('pcr','digest') for c in components):raise ValueError('Choose PCR or direct Type IIS digestion for every component.')
    if any(set(c.source.seq)-set('ACGT') or c.source.file_metadata.get('strandedness')=='single' for c in components):raise ValueError('Golden Gate requires unambiguous double-stranded DNA.')
    direct=[inspect_direct(c.source,enzyme) if c.preparation=='digest' else None for c in components]
    fusions,fixed=resolve_fusions(components,direct,enzyme,circular,overhangs);width=GOLDEN_GATE_ENZYMES[enzyme]['overhang']
    prepared=[];digested=[];primers=[];pairs=[];contexts=[];segments=[];warnings=[]
    for i,c in enumerate(components):
        left=fusions[(i-1)%len(fusions)] if circular or i else (direct[i][1].overhang_5p if direct[i] else c.source.seq[:width])
        right=fusions[i] if circular or i<len(components)-1 else (direct[i][1].overhang_3p if direct[i] else c.source.seq[-width:])
        if direct[i]:
            sequence,fragment,mapping,notes=direct[i];pair=[];warnings.extend(notes)
            if (fragment.overhang_5p,fragment.overhang_3p)!=(left,right):raise ValueError('Direct digest overhang constraints disagree with the selected assembly.')
        else:
            products,pair,notes=prepare_golden_gate([(c.source.name,c.source.seq,left,right)],enzyme,target_tm=target_tm,min_anneal=min_anneal,max_anneal=max_anneal,clamp=clamp)
            sequence=products[0][1];fragment,issues=GoldenGateAssembly(enzyme).process_fragment(c.source.name,sequence)
            if issues:raise ValueError('; '.join(issues))
            mapping=[(0,len(c.source),width,1)];warnings.extend(notes)
            for p,suffix in zip(pair,('F','R')):p.name=f'{i+1}_{c.source.name}_{suffix}'
            contexts.extend((c.source.name,c.source.seq,strand) for strand in (1,-1));primers.extend(pair)
            if fragment.insert!=left+c.source.seq+right:raise ValueError('Literal PCR/digest reconstruction failed.')
        prepared.append((c.source.name,sequence));digested.append(fragment);pairs.append(pair);segments.append(mapping)
    result=GoldenGateAssembly(enzyme).simulate(prepared,circular=circular)
    if not result.success:raise ValueError('\n'.join(result.issues))
    if [f.source_index for f in result.fragments]!=list(range(len(components))):raise ValueError('The selected ends imply a different fragment order. Reorder the inputs before assembly.')
    expected=digested[0].insert;starts=[0]
    for fragment in digested[1:]:
        if expected[-width:]!=fragment.insert[:width]:raise ValueError('Prepared digest ends failed the literal joining check.')
        starts.append(len(expected)-width);expected+=fragment.insert[width:]
    if circular:
        if expected[-width:]!=expected[:width]:raise ValueError('The final digest ends cannot close.')
        expected=expected[:-width]
    if expected!=result.assembled_sequence:raise ValueError('The independent ligation engines disagree.')
    pattern=GOLDEN_GATE_ENZYMES[enzyme]['pattern'];searchable=expected+(expected[:len(pattern)-1] if circular else '')
    if pattern in searchable or _rc(pattern) in searchable:raise ValueError(f'The product recreates a {enzyme} recognition site across a fusion or the circular origin. Choose another enzyme or revise the intended junction.')
    n=len(expected);rotation=origin%n if circular else 0
    product=Sequence(name='Golden_Gate_mixed_product',seq=expected[rotation:]+expected[:rotation],topology='circular' if circular else 'linear')
    product.chemistry=default_chemistry()
    for key in ('dam','dcm','cpg'):
        if all(c.preparation=='pcr' or c.source.chemistry.get(key)=='no' for c in components):product.chemistry[key]='no'
    counts=dict(features=0,primers=0,omitted=0,translation_review=0)
    for i,(c,mapping,start) in enumerate(zip(components,segments,starts)):
        shifted=[(a,b,(destination+start-rotation)%n if circular else destination+start,direction) for a,b,destination,direction in mapping]
        retained=transfer_segments(c.source,product,shifted,issues=warnings,report_outside=True)
        for key,value in retained.items():counts[key]+=value
        if not c.vector:
            lo=start+(width if i else 0);hi=min(start+len(digested[i].insert),n)
            if hi>lo:
                position=(lo-rotation)%n if circular else lo;remaining=hi-lo;color=('#df4b4b','#3686d9')[sum(not x.vector for x in components[:i])%2]
                while remaining:
                    size=min(remaining,n-position);product.history_colors.append(dict(start=position,end=position+size,strand=0,color=color));position=0;remaining-=size
    from core.assembly_junctions import attach_junctions
    rows=[]
    for i,value in enumerate(fusions):
        j=(i+1)%len(components);boundary=(starts[j]-rotation)%n if circular else starts[j]
        rows.append((components[i].source.name,components[j].source.name,boundary,f'{enzyme} fusion {value}; '+('fixed by direct digestion' if fixed[i] else 'added by PCR tails; one copy retained')))
    attach_junctions(product,rows)
    from core.primers import Primer
    for p in primers:
        q=Primer(name=p.name,sequence=p.sequence,description=f'{enzyme} mixed-preparation PCR primer');q.locate(product.seq,product.is_circular);product.primers.append(q)
    product_primers=list(product.primers[-len(primers):]) if primers else []
    product.file_metadata['golden_gate_mixed']=dict(version=1,enzyme=enzyme,origin=origin,overhangs=fusions,fixed=fixed,components=[dict(name=c.source.name,preparation=c.preparation,vector=c.vector,selection=c.selection) for c in components],verified_product=True)
    report='\n'.join([f'Golden Gate mixed PCR/direct assembly — {len(product):,} bp {product.topology}',f'Enzyme: {enzyme}',*[f'{i+1}. {c.source.name}: '+('PCR and digest' if c.preparation=='pcr' else 'Direct digest; no PCR primers') for i,c in enumerate(components)],'PCR template bases are retained. Fusion overhangs added in PCR tails remain once at each junction; this mode does not promise scarless concatenation.',f"Retained annotations: {counts['features']} features, {counts['primers']} source primers; {len(primers)} designed primers.",*warnings,fidelity_report(fusions,ligation_data),'Exact prepared-sequence/end model. No empirical optimization, full reaction chemistry, buffer compatibility, digestion efficiency or experimental-success prediction.'])
    product.comments=report
    return MixedPlan(product,components,prepared,digested,primers,pairs,contexts,fusions,fixed,enzyme,report,segments,warnings,product_primers)

def prepared_document(plan,index,*,digested=False):
    c=plan.components[index];fragment=plan.digested[index]
    if not digested and c.preparation=='digest':return c.source.clone()
    sequence=fragment.insert if digested else plan.prepared[index][1]
    result=Sequence(name=c.source.name+(' digested' if digested else ' PCR'),seq=sequence,topology='linear')
    if c.preparation=='pcr':result.chemistry=pcr_chemistry()
    else:
        result.chemistry=default_chemistry()
        for key in ('dam','dcm','cpg'):result.chemistry[key]=c.source.chemistry.get(key,'unknown')
    if digested:
        result.chemistry.update(left_type='unknown',right_type='unknown',left_phosphate='yes',right_phosphate='yes')
        result.file_metadata['golden_gate_digest']=dict(enzyme=plan.enzyme,left_overhang=fragment.overhang_5p,right_overhang=fragment.overhang_3p,sequence_convention='Consensus reference includes both fusion overhang windows, not a separately trimmed double-stranded core.')
        mapping=plan.source_segments[index]
    else:
        offset=len(plan.primer_pairs[index][0].overlap_region);mapping=[(0,len(c.source),offset,1)]
    transfer_segments(c.source,result,mapping,report_outside=True)
    if c.preparation=='pcr' and not digested:
        from core.primers import Primer
        for p in plan.primer_pairs[index]:
            primer=Primer(name=p.name,sequence=p.sequence);primer.locate(result.seq,False);result.primers.append(primer)
    return result

def link_history(plan,product):
    from core.experiment_history import append_step
    history={'nodes':[],'active':None};parents=[]
    for i,c in enumerate(plan.components):
        original=c.parent_source or c.source;node=append_step(history,original,'Input source: '+original.name,'source',parents=[])
        if c.parent_source is not None and c.preparation=='pcr':node=append_step(history,c.source,'Selected template: '+c.selection,'preparation',parents=[node['id']])
        if c.preparation=='pcr':node=append_step(history,prepared_document(plan,i),'PCR: '+c.source.name,'pcr',parents=[node['id']])
        node=append_step(history,prepared_document(plan,i,digested=True),'Digest with '+plan.enzyme+': '+c.source.name,'preparation',parents=[node['id']]);parents.append(node['id'])
    append_step(history,product,'Golden Gate Assembly','cloning',parents=parents);product._saved_provenance=history;return product
