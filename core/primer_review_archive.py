"""Validate and report saved annotation evidence without applying it to DNA."""
from copy import deepcopy
import csv,io,json,math,re
from core.primers import Primer,reverse_complement
from core.workspace_state import reference_hash


def site_key(primer):
    return (primer.name,primer.sequence,primer.start,primer.end,primer.strand)


def validate_review(value):
    def invalid():raise ValueError('Saved primer review is inconsistent or unsupported. Run a new primer-site search.')
    if not isinstance(value,dict):invalid()
    try:size=len(json.dumps(value,allow_nan=False))
    except (TypeError,ValueError,RecursionError):invalid()
    if size>8_000_000:raise ValueError('Saved primer review exceeds the 8 MB display limit.')
    if type(value.get('version')) is not int or value['version']!=1:invalid()
    n=value.get('length');circular=value.get('circular');digest=value.get('reference_sha256')
    if type(n) is not int or not 1<=n<=500000 or type(circular) is not bool or not isinstance(digest,str) or re.fullmatch('[0-9a-f]{64}',digest) is None:invalid()
    options=value.get('options');sites=value.get('sites')
    if not isinstance(options,dict) or options.get('mode') not in ('exact','hybridization'):invalid()
    if type(options.get('min_match')) is not int or not 8<=options['min_match']<=100 or type(options.get('allow_mismatch')) is not bool:invalid()
    minimum=options.get('min_tm')
    if minimum is not None and (type(minimum) not in (int,float) or not math.isfinite(minimum) or not -50<=minimum<=100):invalid()
    if not isinstance(sites,list) or not 1<=len(sites)<=1000:invalid()
    seen=set()
    for site in sites:
        if not isinstance(site,dict) or not isinstance(site.get('primer'),dict):invalid()
        raw=site['primer'];oligo=raw.get('sequence');a=raw.get('start');b=raw.get('end');strand=raw.get('strand')
        if not isinstance(raw.get('name'),str) or not 1<=len(raw['name'])<=200 or any(c in raw['name'] for c in '\r\n\t'):invalid()
        if not isinstance(oligo,str) or not 8<=len(oligo)<=300 or set(oligo)-set('ACGT'):invalid()
        if any(type(v) is not int for v in (a,b,strand)) or strand not in (-1,1) or not 0<=a<n or not 8<=b-a<=min(n,len(oligo)) or (not circular and b>n):invalid()
        if not isinstance(raw.get('description',''),str) or len(raw.get('description',''))>5000 or type(raw.get('visible',True)) is not bool:invalid()
        if raw.get('color') is not None and (not isinstance(raw['color'],str) or len(raw['color'])>100):invalid()
        if raw.get('tm',0) is None or 'tm' not in site:invalid()
        for temperature in (raw.get('tm',0),site.get('tm')):
            if temperature is not None and (type(temperature) not in (int,float) or not math.isfinite(temperature) or not -500<=temperature<=500):invalid()
        length=b-a;annealed=site.get('annealed');observed=site.get('observed');prefix=site.get('prefix')
        if type(site.get('annealed_length')) is not int or site['annealed_length']!=length or annealed!=oligo[-length:] or prefix!=oligo[:-length]:invalid()
        if not isinstance(observed,str) or len(observed)!=length or set(observed)-set('ACGT'):invalid()
        positions=site.get('mismatch_positions');expected=[len(prefix)+i+1 for i,(x,y) in enumerate(zip(annealed,observed)) if x!=y]
        if not isinstance(positions,list) or any(type(p) is not int for p in positions) or positions!=expected or len(positions)>1:invalid()
        if positions and (not options['allow_mismatch'] or annealed[0]!=observed[0] or annealed[-1]!=observed[-1]):invalid()
        if options['mode']=='exact' and (prefix or positions):invalid()
        if options['mode']=='hybridization' and length<options['min_match']:invalid()
        if minimum is not None and (site.get('tm') is None or site['tm']<minimum):invalid()
        if 'checked' in site and type(site['checked']) is not bool:invalid()
        key=site_key(Primer.from_dict(raw))
        if key in seen:invalid()
        seen.add(key)
    return deepcopy(value)


def review_status(review,sequence):
    """Review is already validated. Recheck source letters, topology and annotation keys."""
    if sequence is None:return dict(source_available=False,reference_matches=False,present=[False]*len(review['sites']),reason='The source document is unavailable.')
    matches=(len(sequence)==review['length'] and sequence.is_circular==review['circular'] and reference_hash(sequence.seq)==review['reference_sha256'])
    reason='Reference matches the saved review.' if matches else 'Reference sequence or topology changed. Historical coordinates cannot be used for navigation.'
    if matches:
        text=sequence.seq+(sequence.seq if sequence.is_circular else '')
        for site in review['sites']:
            p=site['primer'];observed=text[p['start']:p['end']]
            if p['strand']==-1:observed=reverse_complement(observed)
            if observed!=site['observed']:
                matches=False;reason='Saved reference letters disagree with this reference despite its hash. Treat the evidence as unverified; run a new search.';break
    keys={site_key(p) for p in sequence.primers}
    return dict(source_available=True,reference_matches=matches,present=[site_key(Primer.from_dict(s['primer'])) in keys for s in review['sites']],reason=reason)


def review_text(review,status,index):
    s=review['sites'][index];p=s['primer'];n=review['length'];region=f"{p['start']+1}–{p['end']}" if p['end']<=n else f"{p['start']+1}–{n}; 1–{p['end']-n} (across origin)"
    options=review['options'];search=('full-length exact' if options['mode']=='exact' else f"3′ anchored; minimum annealed length {options['min_match']} nt")
    search+='; internal mismatch '+('allowed' if options['allow_mismatch'] else 'off')+'; minimum Tm '+(f"{options['min_tm']:g} °C" if options.get('min_tm') is not None else 'off')
    return '\n'.join([status['reason'],f"{p['name']} | saved region {region} | strand {p['strand']:+}",
        'Annotation key currently present: '+(('yes' if status['present'][index] else 'no') if status['source_available'] else 'unavailable'),
        'Ordered oligo 5′→3′:  '+p['sequence'],'Unmatched 5′ prefix:  '+(s['prefix'] or '(none)'),
        'Annealed oligo 5′→3′: '+s['annealed'],'                     '+''.join('|' if a==b else '^' for a,b in zip(s['annealed'],s['observed'])),
        'Saved reference:     '+s['observed'],'Mismatch positions in ordered oligo: '+(', '.join(map(str,s['mismatch_positions'])) or 'none'),
        'Saved annealed Tm: '+(f"{s['tm']:.1f} °C" if s['tm'] is not None else 'unavailable'),
        'Source SHA-256: '+review['reference_sha256'],'Saved search: '+search,
        'Historical computational evidence; estimates are not recalculated here. This viewer never reapplies primer annotations.'])


def export_review_tsv(review,status):
    out=io.StringIO(newline='');writer=csv.writer(out,delimiter='\t',lineterminator='\n')
    writer.writerow(['reference_sha256','source_available_now','reference_matches_now','reference_status','name','ordered_oligo_5to3','start_1based','end_1based_unrolled','strand','annealed_nt','unmatched_5prime_prefix','annealed_5to3','saved_reference_5to3','mismatch_oligo_positions_1based','saved_tm_celsius','annotation_key_present_now'])
    def safe(text):return "'"+text if text.lstrip().startswith(('=','+','-','@')) else text
    for i,s in enumerate(review['sites']):
        p=s['primer'];writer.writerow([review['reference_sha256'],status['source_available'],status['reference_matches'] if status['source_available'] else '',status['reason'],safe(p['name']),p['sequence'],p['start']+1,p['end'],p['strand'],s['annealed_length'],s['prefix'],s['annealed'],s['observed'],','.join(map(str,s['mismatch_positions'])),s['tm'] if s['tm'] is not None else '',status['present'][i] if status['source_available'] else ''])
    return out.getvalue()
