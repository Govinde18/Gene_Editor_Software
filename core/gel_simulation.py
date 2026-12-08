"""Lane preparation and an explicitly estimated linear-dsDNA mobility model.

vWBR coefficients: https://arxiv.org/abs/0908.0230, equations 3.1–3.2.
Distances are estimates, not a calibration to SnapGene or any individual gel.
"""
from copy import deepcopy
from math import exp, isfinite
import json
from core.sequence import Sequence, normalize_dna

DEFAULT_CONDITIONS = dict(agarose_percent=1.0, field_v_cm=5.0, run_minutes=60.0,
                          gel_length_mm=80.0, buffer='TAE')

# Qualitative illustration of the usual ordering, NOT fitted coefficients or
# measured preparation fractions. NEB: /faqs/what-are-the-additional-bands-i-see-on-the-gel
PLASMID_FORMS = {'supercoiled':'Supercoiled', 'linear':'Linear',
                 'open_circle':'Nicked / open circular', 'dimer':'Supercoiled dimer'}
DEFAULT_PLASMID_FORMS = {
    'supercoiled':dict(enabled=True,mobility=1.35,weight=70.0),
    'linear':dict(enabled=True,mobility=1.0,weight=10.0),
    'open_circle':dict(enabled=True,mobility=.60,weight=20.0),
    'dimer':dict(enabled=False,mobility=1.35,weight=5.0)}


def plasmid_forms(lane):
    value=lane.get('plasmid_forms',DEFAULT_PLASMID_FORMS)
    if not isinstance(value,dict) or set(value)!=set(PLASMID_FORMS):raise ValueError('Invalid plasmid forms')
    for name,settings in value.items():
        if not isinstance(settings,dict) or type(settings.get('enabled')) is not bool:raise ValueError('Invalid plasmid form selection')
        for key,low,high in [('mobility',.1,3),('weight',.1,1000)]:
            number=settings.get(key)
            if type(number) not in (int,float) or not isfinite(number) or not low<=number<=high:raise ValueError('Invalid plasmid display mobility/weight')
        if name=='linear' and settings['mobility']!=1:raise ValueError('The linear reference mobility must be 1')
    if not any(s['enabled'] for s in value.values()):raise ValueError('Select at least one plasmid form')
    return deepcopy(value)


def validate_conditions(value):
    if not isinstance(value, dict):raise ValueError('Invalid gel conditions')
    for key,low,high in [('agarose_percent',.5,4),('field_v_cm',.1,10),
                         ('run_minutes',1,240),('gel_length_mm',20,300)]:
        number=value.get(key)
        if type(number) not in (int,float) or not isfinite(number) or not low<=number<=high:
            raise ValueError(f'Invalid {key}: use {low}–{high}')
    if value.get('buffer') not in ('TAE','TBE','SB'):raise ValueError('Choose TAE, TBE or SB buffer')
    return deepcopy(value)


def estimated_migration_mm(bp, conditions):
    """cm²/(V s) × V/cm × seconds × 10 = mm; never renormalize to a ladder.

    Published coefficients are condition-specific. Buffer is recorded, without
    inventing a universal buffer multiplier. No supercoiled-DNA prediction.
    """
    c=validate_conditions(conditions)
    if type(bp) is not int or not 1<=bp<=100_000_000:raise ValueError('Invalid fragment size')
    concentration=c['agarose_percent']
    large=1.99e-4*exp(-1.59*concentration)
    small=(3.56-.58*concentration)*1e-4
    crossover=7490+2780*concentration
    reciprocal=1/large+(1/small-1/large)*exp(-bp/crossover)
    return 10/reciprocal*c['field_v_cm']*c['run_minutes']*60


def source_snapshot(sequence):
    """Bounded, portable display/molecular data, excluding imported file archives."""
    value=sequence.to_dict()
    value.update(file_metadata={'strandedness':sequence.file_metadata.get('strandedness','double')},
                 workspace={},comments='',description='',source='')
    return validate_source(value)


def validate_source(value):
    if not isinstance(value,dict):raise ValueError('Invalid gel DNA source')
    dna=value.get('seq');name=value.get('name')
    if not isinstance(dna,str) or not 1<=len(dna)<=200_000 or normalize_dna(dna)!=dna:
        raise ValueError('Gel sources require 1–200,000 DNA bases')
    if not isinstance(name,str) or len(name)>1000 or value.get('topology') not in ('linear','circular'):
        raise ValueError('Invalid gel source name/topology')
    for key in ('features','primers'):
        rows=value.get(key,[])
        if not isinstance(rows,list) or len(rows)>2500 or any(not isinstance(row,dict) for row in rows):
            raise ValueError('Use at most 2,500 features/primers per gel source')
    source=Sequence.from_dict(value)
    for feature in source.features:
        if not isinstance(feature.name,str) or not isinstance(feature.type,str):raise ValueError('Invalid feature label')
        for a,b in feature.parts or [(feature.start,feature.end)]:
            if type(a) is not int or type(b) is not int or not 0<=a<b<=len(source):raise ValueError('Invalid feature region')
    for primer in source.primers:
        if not isinstance(primer.name,str) or not isinstance(primer.sequence,str) or len(primer.sequence)>300:
            raise ValueError('Invalid saved primer')
        normalize_dna(primer.sequence)
        if type(primer.start) is not int or type(primer.end) is not int or primer.strand not in (-1,1):raise ValueError('Invalid primer coordinates')
        if primer.is_bound and not (0<=primer.start<len(source) and primer.start<primer.end<=primer.start+len(source) and (source.is_circular or primer.end<=len(source))):raise ValueError('Invalid primer binding region')
    return deepcopy(value)


def empty_lane():
    return dict(source=None,mode='digest',enzymes=[],primers=['',''],primer_names=['Primer 1','Primer 2'])


def validate_lane(lane, source_count):
    from restriction.enzyme_db import ENZYME_DB
    if not isinstance(lane,dict) or lane.get('mode') not in ('digest','pcr','uncut','manual','isolation'):raise ValueError('Invalid gel lane mode')
    plasmid_forms(lane)
    source=lane.get('source')
    if source is not None and (type(source) is not int or not 0<=source<source_count):raise ValueError('Missing gel source')
    enzymes=lane.get('enzymes',[])
    if not isinstance(enzymes,list) or len(enzymes)>4 or any(not isinstance(e,str) or e not in ENZYME_DB for e in enzymes):raise ValueError('Choose up to four known enzymes')
    for key in ('primers','primer_names'):
        rows=lane.get(key,['',''])
        if not isinstance(rows,list) or len(rows)!=2 or any(not isinstance(s,str) or len(s)>300 for s in rows):raise ValueError('Invalid primer pair')
    if lane['mode']=='manual':
        if lane.get('invalid_manual'):raise ValueError('Enter whole-number fragment sizes separated by commas before saving or simulating this lane.')
        sizes=lane.get('sizes',[])
        if not isinstance(sizes,list) or len(sizes)>200 or any(type(s) is not int or not 1<=s<=100_000_000 for s in sizes):raise ValueError('Invalid manual band sizes')
        if not isinstance(lane.get('name',''),str) or len(lane.get('name',''))>1000:raise ValueError('Invalid lane name')
    return deepcopy(lane)


def simulate_lane(lane, source=None):
    """Return sizes plus source-coordinate evidence; no efficiency/yield model."""
    validate_lane(lane,1 if source is not None else 0)
    if lane['mode']=='manual':return dict(name=lane.get('name','Manual'),bands=[dict(size=s,ranges=[]) for s in sorted(lane.get('sizes',[]),reverse=True)],sites=[],note='Manual linear DNA sizes.')
    if source is None:return dict(name='',bands=[],sites=[],note='Choose a DNA source for this lane.')
    template=Sequence.from_dict(validate_source(source))
    result=dict(name=template.name,bands=[],sites=[],note='')
    if template.file_metadata.get('strandedness')=='single':raise ValueError('Gel simulation currently supports double-stranded DNA only.')
    n=len(template)
    def ranges(start,end):return [[start,min(end,n)]]+([[0,end-n]] if end>n else [])
    if lane['mode']=='isolation':
        if not template.is_circular:raise ValueError('Plasmid isolation requires a circular DNA source. Use uncut for linear DNA.')
        settings=plasmid_forms(lane)
        result['bands']=[dict(size=n*(2 if name=='dimer' else 1),ranges=[[0,n]],
            conformation=name,form_label=PLASMID_FORMS[name],mobility_factor=s['mobility'],weight=s['weight'],illustrative=True)
            for name,s in settings.items() if s['enabled']]
        result['note']='Plasmid isolation: illustrative forms, not predicted sample composition. Labels give true DNA length; topology changes mobility. Spacing and brightness are adjustable, not measured coefficients or yields.'
        return result
    if lane['mode']=='pcr':
        from core.primers import Primer
        from core.pcr_plan import plan_pcr
        if not all(lane['primers']):result['note']='Please specify two primers.';return result
        primers=[Primer(name=name,sequence=normalize_dna(dna)) for name,dna in zip(lane.get('primer_names',['Primer 1','Primer 2']),lane['primers'])]
        products,counts=plan_pcr(template,*primers,min_match=12)
        if len(products)>200:raise ValueError('More than 200 possible PCR products. Choose more specific primers.')
        result['bands']=[dict(size=p.size,ranges=ranges(p.f_start,p.f_start+p.template_span),tails=[len(p.f_tail),len(p.r_tail)]) for p in products]
        result['note']=f'{len(products)} possible PCR product(s); primer sites {counts[0]} / {counts[1]}. 5′ tails retained once. Bands do not predict PCR yield.'
        return result
    if lane['mode']=='digest' and lane.get('enzymes'):
        from core.engine import CoreEngine
        from restriction.digest import RestrictionDigestEngine
        engine=CoreEngine();engine.sequence=template
        digest=RestrictionDigestEngine(engine).digest(list(dict.fromkeys(lane['enzymes'])))
        result['sites']=[vars(s) for s in digest.cut_sites]
        if digest.cut_sites:
            result['bands']=[dict(size=f.size,ranges=ranges(f.start,f.start+f.size)) for f in sorted(digest.fragments,key=lambda f:-f.size)]
            result['note']=f'{len(digest.cut_sites)} cut site(s); {len(digest.fragments)} linear fragment(s). Complete digest assumed; declared methylation is respected.'
            return result
    if template.is_circular:
        result['bands']=[dict(size=n,ranges=[[0,n]],conformation='supercoiled',form_label='Supercoiled',mobility_factor=plasmid_forms(lane)['supercoiled']['mobility'],weight=1.0,illustrative=True)]
        result['note']=f'Uncut plasmid: {n:,} bp, shown as a supercoiled form with illustrative mobility. Choose Plasmid isolation to view a mixture. No cutters acted; no linearization is assumed.'
    else:
        result['bands']=[dict(size=n,ranges=[[0,n]])];result['note']='Uncut linear DNA.'
    return result


def simulate_gel(sources,lanes):
    if not isinstance(sources,list) or not isinstance(lanes,list) or len(sources)>30 or len(lanes)>26:raise ValueError('Use at most 26 sample lanes and 30 sources')
    if sum(len(s.get('seq','')) for s in sources if isinstance(s,dict))>2_000_000:raise ValueError('Gel DNA sources exceed 2 million total bases')
    cache={};previews={};results=[]
    for lane in lanes:
        validate_lane(lane,len(sources));source=sources[lane['source']] if lane.get('source') is not None else None
        key=json.dumps([lane,source],sort_keys=True)
        if key not in cache:
            local=deepcopy(lane);local['source']=0 if source is not None else None
            try:cache[key]=simulate_lane(local,source)
            except (ValueError,TypeError,KeyError,AttributeError) as exc:cache[key]=dict(name=source.get('name','') if source else '',bands=[],sites=[],note=str(exc),error=True)
        if source is not None:
            source_key=lane['source']
            if source_key not in previews:
                from restriction.digest import find_sites
                from restriction.enzyme_db import COMMON_ENZYMES
                previews[source_key]=[vars(site) for name in COMMON_ENZYMES for site in find_sites(source['seq'],name,source['topology']=='circular',source.get('chemistry'))][:500]
            selected={(s['enzyme'],s['cut_top']) for s in cache[key]['sites']}
            cache[key]['preview_sites']=cache[key]['sites']+[s for s in previews[source_key] if (s['enzyme'],s['cut_top']) not in selected]
        results.append(deepcopy(cache[key]))
    return results


def validate_scene(data):
    if not isinstance(data,dict) or data.get('format')!='gge-gel' or data.get('version')!=2:raise ValueError('Choose a Govinde gel workspace')
    sources=data.get('sources');lanes=data.get('lane_settings')
    if not isinstance(sources,list) or len(sources)>30 or not isinstance(lanes,list) or not 1<=len(lanes)<=26:raise ValueError('Invalid gel sources/lanes')
    if sum(len(s.get('seq','')) for s in sources if isinstance(s,dict))>2_000_000:raise ValueError('Gel DNA sources exceed 2 million total bases')
    for source in sources:validate_source(source)
    for lane in lanes:validate_lane(lane,len(sources))
    validate_conditions(data.get('conditions'))
    ladder=data.get('ladder')
    if not isinstance(ladder,list) or not 1<=len(ladder)<=200 or any(type(s) is not int or not 1<=s<=100_000_000 for s in ladder):raise ValueError('Invalid ladder sizes')
    if data.get('calibration'):
        from core.gel_calibration import validate_calibration
        validate_calibration(data['calibration'])
    return deepcopy(data)
