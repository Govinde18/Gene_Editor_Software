"""Sequence-level Gibson simulation from explicitly prepared DNA components.

Each PCR is reconstructed from its literal primers before any overlaps are
joined. Direct fragments are never given invented tails. This does not model
reaction kinetics, exonuclease processivity, yield or experimental success.
"""
from dataclasses import dataclass, field, replace
from math import isfinite
from core.sequence import Sequence, normalize_dna
from core.cloning_annotations import transfer_segments
from cloning.gibson import GibsonAssembly, GibsonPrimer, _rc
from primer_design.tm_calculator import tm_nearest_neighbor


@dataclass
class GibsonComponent:
    source: Sequence
    pcr: bool = True
    forward_name: str = ''
    reverse_name: str = ''
    vector: bool = False
    added_prefix: str = ''
    added_suffix: str = ''
    parent_source: Sequence = None
    selection: str = ''
    strandedness: str = 'double'
    ordered_sequence: str = ''
    strand: int = 1


@dataclass
class GibsonSimulation:
    product: Sequence
    primers: list
    junctions: list
    pcr_products: list
    warnings: list
    components: list
    primer_contexts: list
    overlap_temperatures: list
    preparation_steps: list
    annotation_counts: dict = field(default_factory=dict)
    method_name: str = "Gibson Assembly"

    def report(self):
        lines=[f'{self.method_name} simulation — {len(self.product):,} bp {self.product.topology}',
               'Literal input sequences and terminal junctions verified; ordered oligo orientation preserved.' if any(c.strandedness=='single' for c in self.components) else 'PCR-tail reconstruction from literal primers; all terminal junctions verified.',
               'Sequence simulation only; no yield or experimental-success prediction.',
               'Tm: application DNA_NN3/Owczarzy defaults, not SnapGene duplex thermodynamics.', '']
        for i,(component,step) in enumerate(zip(self.components,self.preparation_steps)):
            unit='nt' if component.strandedness=='single' else 'bp'
            lines.append(f'{i+1}. {component.source.name}: {step["kind"]}; {len(step["sequence"]):,} {unit} prepared DNA')
            if component.strandedness=='single':
                lines.append(f'  Ordered oligo (5′→3′): {step["sequence"]}; assembly orientation {component.strand:+d}.')
        lines.append('\nAssembly overlaps:')
        for (left,right,dna),tm in zip(self.junctions,self.overlap_temperatures):
            lines.append(f'{left} → {right}: {len(dna)} bp; estimated Tm {tm:.1f} °C; {dna}')
        source_bases=sum(len(c.source) for c in self.components)
        added=sum(map(len,self.pcr_products))-source_bases
        consumed=sum(len(dna) for _,_,dna in self.junctions)
        lines.extend(['',f'Product length: {source_bases:,} input bases + {added:,} preparation-added bases − {consumed:,} shared overlap bases = {len(self.product):,} bp.',
                      'PCR templates retain their supplied sequence. Already prepared overlapping fragments must be used directly to consume their existing overlaps.'])
        lines.append('\nPCR primers (ordered 5′→3′):')
        for p in self.primers:
            lines.extend((f'{p.name}: {p.sequence}',f'  Added tail {len(p.overlap_region)} nt; annealing {len(p.annealing_region)} nt, {p.tm_annealing:.1f} °C'))
        if not self.primers:lines.append('None — directly prepared fragments.')
        from core.cloning_annotations import annotation_summary
        lines.extend(['',*annotation_summary(self.annotation_counts)])
        if self.warnings:lines.extend(['\nReview:',*self.warnings])
        return '\n'.join(lines)


def simulate_gibson(components, *, circular=True, overlap=20, overlap_tm=None,
                    junction_lengths=None, junction_tms=None, target_tm=60,
                    min_anneal=18, max_anneal=30, split=False, origin=0, method_name="Gibson Assembly"):
    if method_name not in ("Gibson Assembly","In-Fusion","NEBuilder HiFi"):raise ValueError("Unknown homology assembly method.")
    if any(not isinstance(c,GibsonComponent) for c in components):raise ValueError("Use prepared DNA component records.")
    components=[replace(c,added_prefix=normalize_dna(c.added_prefix),added_suffix=normalize_dna(c.added_suffix)) for c in components]
    if any(c.strandedness not in ('double','single') for c in components):raise ValueError('Declare double-stranded DNA or a single-stranded oligo.')
    if any(c.source.file_metadata.get('strandedness')=='single' and c.strandedness!='single' for c in components):raise ValueError('A single-stranded source requires the NEBuilder single-stranded oligo workflow or explicit double-stranded preparation.')
    single=[i for i,c in enumerate(components) if c.strandedness=='single']
    if single:
        if method_name!='NEBuilder HiFi' or single!=[1] or len(components)!=2 or not components[0].vector or not circular:
            raise ValueError('Single-stranded insertion requires NEBuilder HiFi, one prepared vector and one oligo, with a circular product.')
        if any(c.pcr for c in components) or components[0].source.is_circular:
            raise ValueError('Use an explicitly opened linear vector and the oligo directly. Prepare vector PCR separately before this operation.')
        c=components[1]
        if c.source.is_circular or type(c.strand) is not int or c.strand not in (-1,1):raise ValueError('Use a linear oligo with a declared forward or reverse orientation.')
        ordered=normalize_dna(c.ordered_sequence or (c.source.seq if c.strand==1 else _rc(c.source.seq)))
        if (ordered if c.strand==1 else _rc(ordered))!=normalize_dna(c.source.seq):raise ValueError('Ordered oligo and assembly orientation disagree.')
        components[1]=replace(c,ordered_sequence=ordered)
    if not 1<=len(components)<=11:raise ValueError('Choose 1–11 DNA components (up to a vector and ten inserts).')
    if type(origin) is not int or origin<0:raise ValueError('Use a nonnegative integer product-origin offset.')
    if not circular and len(components)<2:raise ValueError('Linear assembly needs at least two fragments.')
    if type(overlap) is not int or not 15<=overlap<=60:raise ValueError('Use a minimum overlap of 15–60 bp.')
    if not isfinite(target_tm) or not 45<=target_tm<=75 or not 15<=min_anneal<=max_anneal<=45:
        raise ValueError('Check PCR target Tm and annealing lengths.')
    count=len(components);boundaries=count if circular else count-1
    lengths=list(junction_lengths) if junction_lengths is not None else [overlap]*boundaries
    temperatures=list(junction_tms) if junction_tms is not None else [overlap_tm]*boundaries
    if len(lengths)!=boundaries or any(type(n) is not int or not 15<=n<=60 for n in lengths):
        raise ValueError(f'Provide {boundaries} junction lengths between 15 and 60 bp.')
    if len(temperatures)!=boundaries or any(t is not None and (not isfinite(t) or not 20<=t<=80) for t in temperatures):
        raise ValueError('Overlap Tm targets must be 20–80 °C, one per junction.')
    dna=[normalize_dna(c.added_prefix+c.source.seq+c.added_suffix) for c in components]
    if any((c.added_prefix or c.added_suffix) and not c.pcr for c in components):
        raise ValueError('Adding junction bases requires PCR preparation of the affected fragment.')
    if sum(map(len,dna))>200_000:raise ValueError(f'Interactive {method_name} simulation is limited to 200,000 input bases.')
    if any(set(s)-set('ACGT') or (not 31<=len(s)<=200 if c.strandedness=='single' else len(s)<40) for c,s in zip(components,dna)):
        raise ValueError('Use unambiguous A/C/G/T fragments of at least 40 bp, or a single-stranded oligo of 31–200 nt.')
    left=['']*count;right=['']*count;junctions=[];actual_lengths=[];actual_tms=[];warnings=[]
    for i,(minimum,target) in enumerate(zip(lengths,temperatures)):
        j=(i+1)%count;a,b=components[i],components[j];found=None
        if a.pcr or b.pcr:
            existing=next((n for n in range(min(60,len(dna[i]),len(dna[j])),14,-1)
                           if dna[i][-n:]==dna[j][:n]),0)
            if existing:
                warnings.append(f'{a.source.name} → {b.source.name}: inputs already share {existing} terminal bases, but PCR design retains both input sequences and adds new overlap tails. If these are already prepared overlapping fragments, use them directly instead of as PCR templates. Review the junction sequence before ordering primers.')
        # With no PCR, retain the longest exact terminal overlap. Otherwise the
        # smallest allowed overlap meeting both requested length and Tm wins.
        sizes=range(min(60,len(dna[i]),len(dna[j])) ,minimum-1,-1) if not a.pcr and not b.pcr else range(minimum,61)
        for n in sizes:
            if not a.pcr and not b.pcr:
                shared=dna[i][-n:]
                if shared!=dna[j][:n]:continue
                from_a=0
            else:
                from_a=n//2 if split and a.pcr and b.pcr else (n if b.pcr else 0)
                from_b=n-from_a
                if from_a>len(dna[i]) or from_b>len(dna[j]):continue
                shared=(dna[i][-from_a:] if from_a else '')+dna[j][:from_b]
            tm=tm_nearest_neighbor(shared)
            if target is None or tm>=target:found=(n,from_a,shared,tm);break
        if found is None:
            raise ValueError(f'{a.source.name} → {b.source.name}: no compatible overlap satisfies {minimum} bp'+(f' and {target:g} °C' if target is not None else '')+' within 60 bp. Change preparation or parameters.')
        n,from_a,shared,tm=found
        if a.pcr or b.pcr:
            left[j]=dna[i][-from_a:] if from_a else ''
            right[i]=dna[j][:n-from_a]
        junctions.append((a.source.name,b.source.name,shared));actual_lengths.append(n);actual_tms.append(tm)
    if single and sum(actual_lengths)>=len(dna[1]):raise ValueError('The oligo must contain a nonempty insert between its two homology arms.')
    if single:warnings.append('Single-stranded insertion is an exact sequence reconstruction. Complementary product DNA is inferred; heteroduplex intermediates, folding, reaction chemistry and yield are not predicted.')
    engine=GibsonAssembly();primers=[];contexts=[];prepared=[];steps=[]
    for i,c in enumerate(components):
        s=normalize_dna(c.source.seq)
        if c.pcr:
            f=engine._extend_for_tm(s,0,target_tm,min_anneal,max_anneal)
            r=engine._extend_for_tm_rc(s,target_tm,min_anneal,max_anneal)
            prefix=left[i]+c.added_prefix;suffix=c.added_suffix+right[i]
            label='Vector' if c.vector else f'{sum(not previous.vector for previous in components[:i])+1}_{c.source.name}'
            pair=[GibsonPrimer(c.forward_name.strip() or label+'_F',prefix+f,prefix,f),
                  GibsonPrimer(c.reverse_name.strip() or label+'_R',_rc(suffix)+r,_rc(suffix),r)]
            if not s.startswith(pair[0].annealing_region) or not s.endswith(_rc(pair[1].annealing_region)):
                raise ValueError('PCR primers do not bind the selected template ends.')
            amplicon=pair[0].overlap_region+s+_rc(pair[1].overlap_region)
            if amplicon!=left[i]+c.added_prefix+s+c.added_suffix+right[i]:raise ValueError('PCR reconstruction failed.')
            primers.extend(pair);contexts.extend([(c.source.name,s,1),(c.source.name,s,-1)])
            for p in pair:
                if p.tm_annealing<target_tm:warnings.append(f'{p.name}: annealing Tm below requested target; review primer.')
                if p.length>65:warnings.append(f'{p.name}: {p.length} nt; review long oligo.')
            steps.append(dict(kind='PCR',sequence=amplicon,primers=pair))
        else:
            amplicon=s;steps.append(dict(kind='Single-stranded oligo' if c.strandedness=='single' else 'Direct fragment',sequence=c.ordered_sequence if c.strandedness=='single' else s,assembly_sequence=s,primers=[]))
        prepared.append(amplicon)
    assembled=prepared[0];starts=[len(left[0])+len(components[0].added_prefix)]
    for i in range(1,count):
        n=actual_lengths[i-1]
        if assembled[-n:]!=prepared[i][:n]:raise ValueError('Prepared fragments do not share the specified terminal homology.')
        starts.append(len(assembled)-n+len(left[i])+len(components[i].added_prefix));assembled+=prepared[i][n:]
    if circular:
        n=actual_lengths[-1]
        if len(assembled)<=n or assembled[-n:]!=assembled[:n]:raise ValueError('Prepared fragments cannot close the circular junction.')
        assembled=assembled[:-n]
    # Keep fragment 1's core at the origin, then apply an explicit requested
    # circular origin. No arbitrary rotation test is used as assembly evidence.
    rotation=(len(left[0])+origin)%len(assembled) if circular else 0
    product=Sequence(name=method_name.replace(' ','_')+'_product',seq=assembled[rotation:]+assembled[:rotation],topology='circular' if circular else 'linear')
    from core.chemistry import default_chemistry
    product.chemistry=default_chemistry()
    for modification in ('dam','dcm','cpg'):
        if all(c.pcr or c.source.chemistry.get(modification)=='no' for c in components):product.chemistry[modification]='no'
    rows=[];counts={};n=len(product)
    for i,(c,start) in enumerate(zip(components,starts)):
        offset=(start-rotation)%n if circular else start
        trim_left=actual_lengths[i-1] if c.strandedness=='single' else 0
        trim_right=actual_lengths[i] if c.strandedness=='single' else 0
        counts[f'component {i+1}']=transfer_segments(c.source,product,[(trim_left,len(c.source)-trim_right,(offset+trim_left)%n if circular else offset+trim_left,1)],issues=warnings)
        if not c.vector:
            color=('#df4b4b','#3686d9')[sum(not previous.vector for previous in components[:i])%2]
            remaining=min(len(c.source)+len(c.added_prefix)+len(c.added_suffix)-trim_left-trim_right,n);position=(offset-len(c.added_prefix)+trim_left)%n if circular else offset-len(c.added_prefix)+trim_left
            while remaining:
                size=min(remaining,n-position);product.history_colors.append(dict(start=position,end=position+size,strand=0,color=color))
                remaining-=size;position=0
    for i,((a,b,shared),tm) in enumerate(zip(junctions,actual_tms)):
        j=(i+1)%count
        boundary=(starts[j]-rotation)%n if circular else starts[j]-rotation
        rows.append((a,b,boundary,f'{len(shared)} bp exact terminal homology; estimated Tm {tm:.1f} °C; {shared}'))
    from core.assembly_junctions import attach_junctions
    attach_junctions(product,rows)
    # Persist a bounded preparation manifest in native files, independently of
    # the restorable graph added when the user chooses Assemble.
    product.file_metadata['gibson_simulation' if method_name=='Gibson Assembly' else 'homology_simulation']=dict(version=1,method=method_name,circular=circular,components=[dict(name=c.source.name,pcr=c.pcr,length=len(c.source),source_name=(c.parent_source or c.source).name,source_length=len(c.parent_source or c.source),selection=c.selection,added_prefix=c.added_prefix,added_suffix=c.added_suffix) for c in components],overlaps=[dict(length=len(s),sequence=s,tm=t) for (_,_,s),t in zip(junctions,actual_tms)])
    if single:
        manifest=product.file_metadata['homology_simulation'];manifest['version']=2
        manifest['components'][1].update(strandedness='single',ordered_sequence=components[1].ordered_sequence,strand=components[1].strand,left_homology=actual_lengths[0],right_homology=actual_lengths[1])
    scopes={}
    for i,c in enumerate(components):
        scope=scopes.setdefault('vector' if c.vector else 'donor',dict(features=0,primers=0,omitted=0,translation_review=0))
        for key,value in counts[f'component {i+1}'].items():scope[key]+=value
    result=GibsonSimulation(product,primers,junctions,[step['sequence'] for step in steps],warnings,components,contexts,actual_tms,steps,scopes,method_name)
    product.comments=result.report()
    return result


def prepared_document(plan,index):
    """The actual prepared molecule, with verified template annotations."""
    component=plan.components[index];step=plan.preparation_steps[index]
    prepared=Sequence(name=component.source.name+' prepared',seq=step['sequence'],topology='linear')
    from core.chemistry import pcr_chemistry,validate_chemistry
    prepared.chemistry=pcr_chemistry() if component.pcr else validate_chemistry(component.source.chemistry)
    offset=len(step['primers'][0].overlap_region) if component.pcr else 0
    issues=[];transfer_segments(component.source,prepared,[(0,len(component.source),offset,component.strand if component.strandedness=='single' else 1)],issues=issues)
    if component.strandedness=='single':
        prepared.name=component.source.name+' ordered oligo'
        prepared.file_metadata.update(strandedness='single',assembly_orientation=component.strand,ordered_oligo=step['sequence'])
        prepared.comments='Actual ordered 5′→3′ single-stranded oligo. Assembly orientation: '+str(component.strand)+'.'
    from core.primers import Primer
    for p in step['primers']:
        primer=Primer(name=p.name,sequence=p.sequence);primer.locate(prepared.seq,False);prepared.primers.append(primer)
    if issues:prepared.comments='\n'.join(issues)
    return prepared


def link_gibson_history(plan,product):
    """Record source → PCR/direct preparation → assembly, with primer evidence."""
    from core.experiment_history import append_step
    history={'nodes':[],'active':None};parents=[]
    for index,(component,step) in enumerate(zip(plan.components,plan.preparation_steps)):
        original=component.parent_source or component.source
        source=append_step(history,original,'Input: '+original.name,'source',parents=[])
        if component.parent_source is not None and component.strandedness!='single':
            source=append_step(history,component.source,'Selected/oriented template: '+component.selection,'preparation',parents=[source['id']])
        preparation=prepared_document(plan,index)
        node=append_step(history,preparation,step['kind']+': '+component.source.name,'pcr' if component.pcr else 'preparation',parents=[source['id']])
        parents.append(node['id'])
    append_step(history,product,plan.method_name,'cloning',parents=parents)
    product._saved_provenance=history
    return product
