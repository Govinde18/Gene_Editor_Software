"""Local PAM discovery and published, explicitly scoped CRISPRscan/MIT scores."""
from pathlib import Path
from collections import Counter
import csv,re,hashlib,sys,math
from functools import lru_cache
from Bio.Data.IUPACData import ambiguous_dna_values
from core.sequence import normalize_dna,COMPLEMENT

DATA=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))/'third_party/crispr'

@lru_cache(maxsize=1)
def _activity_weights():
    with (DATA/'crisprscan_coefficients.csv').open() as f:return tuple((k.strip('"'),float(v)) for k,v in list(csv.reader(f))[1:])

@lru_cache(maxsize=1)
def _mit_weights():
    with (DATA/'mit.weights.txt').open() as f:rows=[line.split() for line in f if line.strip()]
    weights=tuple(float(row[-1]) for row in rows if len(row)>1 and row[0].strip('"').isdigit())
    if len(weights)!=20 or any(not 0<=w<=1 for w in weights):raise ValueError('MIT scoring weights are missing or invalid')
    return weights


def crisprscan(context):
    if len(context)!=35 or set(context)-set('ACGT') or context[27:29]!='GG':return None
    weights=_activity_weights()
    score=0
    for key,value in weights:
        key=key.strip('"');weight=float(value)
        if key=='Intercept':score+=weight
        else:
            motif=re.sub('[0-9]','',key);position=int(re.sub('[ACGT]','',key))-1
            if context[position:position+len(motif)]==motif:score+=weight
    return score


def mit_score(spacer,off_target):
    if len(spacer)!=20 or len(off_target)!=20 or set(spacer+off_target)-set('ACGT'):return None
    weights=_mit_weights()
    positions=[i for i,(a,b) in enumerate(zip(spacer,off_target)) if a!=b];m=len(positions)
    if not m:return 1.0
    distance=19 if m==1 else (max(positions)-min(positions))/(m-1)
    return math.prod(1-weights[i] for i in positions)/(m*m)/((19-distance)/19*4+1)


def _parts(indices):
    ordered=sorted(set(indices));parts=[];start=previous=ordered[0]
    for p in ordered[1:]:
        if p!=previous+1:parts.append([start,previous+1]);start=p
        previous=p
    parts.append([start,previous+1]);return parts


def find_guides(sequence,pam='NGG',guide_length=20,pam_side='3prime',circular=False,limit=5000):
    sequence=normalize_dna(sequence);pam=normalize_dna(pam);n=len(sequence)
    if not sequence or n>500000 or not 2<=len(pam)<=8 or not 17<=guide_length<=30 or pam_side not in ('3prime','5prime') or n<guide_length+len(pam):raise ValueError('Use DNA up to 500 kb, 17–30 nt guides and a 2–8 nt PAM')
    pattern=[set(ambiguous_dna_values[c]) for c in pam];results=[]
    for strand,text in ((1,sequence),(-1,sequence.translate(COMPLEMENT)[::-1])):
        def extract(a,b):
            if not circular and (a<0 or b>n):return None
            return ''.join(text[p%n] for p in range(a,b))
        for p in range(n if circular else n-len(pam)+1):
            actual=extract(p,p+len(pam))
            if any(base not in permitted for base,permitted in zip(actual,pattern)):continue
            a=p-guide_length if pam_side=='3prime' else p+len(pam);b=a+guide_length;guide=extract(a,b)
            if guide is None or set(guide)-set('ACGT'):continue
            positions=[q%n if strand==1 else n-1-q%n for q in range(a,b)];parts=_parts(positions)
            context=extract(a-6,p+len(pam)+6) if pam_side=='3prime' and guide_length==20 and actual[1:]=='GG' and len(actual)==3 and n>=35 else None
            score=crisprscan(context) if context else None
            cut=(a+guide_length-3)%n if pam_side=='3prime' and guide_length==20 and actual[1:]=='GG' and len(actual)==3 else None
            if cut is not None and strand==-1:cut=(-cut)%n
            key=hashlib.sha256((sequence+str((parts,strand,pam,guide_length,pam_side))).encode()).hexdigest()[:20]
            results.append(dict(id=key,sequence=guide,pam=actual,strand=strand,start=min(positions),end=max(positions)+1,parts=parts,gc=100*(guide.count('G')+guide.count('C'))/guide_length,
                poly_t='TTTT' in guide,context=context,crisprscan=score,cut_after=cut if cut else n if cut is not None else None))
            if len(results)>=limit:return results,True
    return results,False


def analyze_guides(sequence,pam='NGG',guide_length=20,pam_side='3prime',circular=False,backgrounds=None,max_mismatches=3):
    sequence=normalize_dna(sequence);pam=normalize_dna(pam)
    if type(max_mismatches) is not int or not 0<=max_mismatches<=4:raise ValueError('Choose 0–4 mismatches for local off-target search')
    guides,truncated=find_guides(sequence,pam,guide_length,pam_side,circular)
    data=backgrounds or [dict(name='Current document',sequence=sequence,circular=circular)]
    if len(data)>10 or sum(len(r.get('sequence','')) for r in data)>2000000:raise ValueError('Local off-target review is limited to 10 records / 2 million bases; it is not a whole-genome service')
    candidates=[]
    for index,r in enumerate(data):
        sites,cut=find_guides(r['sequence'],pam,guide_length,pam_side,r.get('circular',False),limit=50001)
        if cut or len(candidates)+len(sites)>50000:raise ValueError('Background contains too many candidate sites; use a smaller reviewed reference set')
        candidates.extend((index,r.get('name',str(index)),site) for site in sites)
    # Keep the expensive mismatch census bounded; discovery still shows all guides.
    for guide in guides[:100]:
        counts=Counter();matches=[];scores=[];skipped_source=False
        for index,name,site in candidates:
            if not skipped_source and data[index]['sequence']==sequence and site['parts']==guide['parts'] and site['strand']==guide['strand']:
                skipped_source=True;continue
            mismatches=sum(a!=b for a,b in zip(guide['sequence'],site['sequence']))
            if mismatches>max_mismatches:continue
            counts[mismatches]+=1;score=mit_score(guide['sequence'],site['sequence']) if guide_length==20 and len(site['pam'])==3 and site['pam'][1:]=='GG' else None
            if score is not None:scores.append(score)
            if len(matches)<100:matches.append(dict(record=name,parts=site['parts'],strand=site['strand'],sequence=site['sequence'],pam=site['pam'],mismatches=mismatches,mit=score))
        guide.update(local_counts=dict(counts),off_targets=matches,local_specificity=1/(1+sum(scores)) if guide_length==20 and pam=='NGG' else None,off_target_scope='Supplied sequences only; first 100 guides; 0–4 substitutions, no bulges or alternative PAMs')
    return dict(reference_sha256=hashlib.sha256(sequence.encode()).hexdigest(),guides=guides,truncated=truncated,
        models=dict(activity='CRISPRscan / Moreno-Mateos 2015; 35 nt context; SpCas9 NGG; T7/zebrafish training, not a universal activity guarantee',off_target='MIT / Hsu 2013 mismatch weights; local supplied-sequence aggregate only'),
        scope='No sequence is uploaded. This is not genome-wide specificity, chromatin modelling or experimental validation. Only the first 100 discovered guides receive a local mismatch census.')
