"""Bounded, explicit PCR site-pair proposals; no experimental yield prediction."""
import math
from core.primers import Primer, reverse_complement
from core.hybridization import binding_sites
from core.sequence_orientation import _parts, POSITIONAL_QUALIFIERS
from primer_design.tm_calculator import gc_content
MAX_TOTAL_PRODUCT_BASES=10_000_000


class PCRResult:
    def __init__(self, template, fwd, rev, f_start, f_end, r_start, r_end):
        n=len(template)
        if not n or fwd.strand!=1 or rev.strand!=-1:
            raise ValueError('Choose an inward-facing forward/reverse site pair.')
        for a,b,p in ((f_start,f_end,fwd),(r_start,r_end,rev)):
            if not 0<=a<n or not 1<=b-a<=min(n,len(p.sequence)) or (not template.is_circular and b>n):
                raise ValueError('Invalid primer binding coordinates.')
        # Unroll the reverse site relative to the forward site, at most once.
        r_unrolled=r_start+(n if template.is_circular and r_start<f_start else 0)
        end=r_unrolled+r_end-r_start
        if r_unrolled<f_end or end-f_start>n:
            raise ValueError('Primer sites overlap, face outward, or require more than one template revolution.')
        self.template=template;self.fwd=fwd;self.rev=rev
        self.f_start,self.f_end,self.r_start,self.r_end=f_start,f_end,r_start,r_end
        self.template_span=end-f_start;self.wraps=end>n
        core=(template.seq+template.seq if template.is_circular else template.seq)[f_start:end]
        self.f_tail=fwd.sequence[:len(fwd.sequence)-(f_end-f_start)]
        self.r_tail=rev.sequence[:len(rev.sequence)-(r_end-r_start)]
        interior=core[f_end-f_start:len(core)-(r_end-r_start)].upper()
        self.amplicon=fwd.sequence.upper()+interior+reverse_complement(rev.sequence.upper())
        self.size=len(self.amplicon);self.ambiguous_bases=sum(base not in 'ACGT' for base in self.amplicon)
        self.gc=gc_content(self.amplicon) if not self.ambiguous_bases else None
        self.tm=81.5+16.6*math.log10(.05)+.41*self.gc-675/self.size if self.gc is not None else None
        self.feature_warnings=[]

    def features_in_amplicon(self):
        n=len(self.template);out=[];self.feature_warnings=[]
        for feature in self.template.features:
            mapped=[];complete=True
            for a,b in _parts(feature,n,self.template.is_circular):
                if not 0<=a<b<=n:complete=False;break
                left=(a-self.f_start)%n if self.template.is_circular else a-self.f_start
                right=left+b-a
                if left<0 or right>self.template_span:complete=False;break
                mapped.append([left+len(self.f_tail),right+len(self.f_tail)])
            if not complete or not mapped:continue
            # Never silently retain source-coordinate translation exceptions.
            if any(k in feature.qualifiers for k in POSITIONAL_QUALIFIERS):
                self.feature_warnings.append(f'{feature.label}: omitted (positional qualifiers require review)');continue
            qualifiers=dict(feature.qualifiers)
            # Primer-directed substitutions may invalidate archived translations.
            qualifiers.pop('translation',None)
            out.append(feature.copy(start=min(a for a,b in mapped),end=max(b for a,b in mapped),
                parts=mapped if feature.parts or len(mapped)>1 else [],qualifiers=qualifiers))
        return out


def plan_pcr(template, first, second, min_match=12):
    """Enumerate supported products without selecting the first repeated site."""
    if not 8<=min_match<=100:raise ValueError('Use a minimum 3′ match of 8–100 bases.')
    if not 1<=len(template)<=200000:raise ValueError('PCR site review supports templates up to 200 kb.')
    for p in (first,second):
        if not 8<=len(p.sequence)<=300 or set(p.sequence.upper())-set('ACGT'):
            raise ValueError('Use resolved A/C/G/T primers of 8–300 bases; ambiguous bases are not discarded.')
    hits=[]
    for primer in (first,second):
        sites=binding_sites(template.seq,primer.sequence,template.is_circular,min_match,-50)
        if len(sites)>200:raise ValueError('More than 200 sites for one primer; increase the minimum match.')
        hits.append(sites)
    if len(hits[0])*len(hits[1])>10000:raise ValueError('Too many site pairs; increase the minimum match.')
    results=[];total_bases=0
    for a in hits[0]:
        for b in hits[1]:
            if a[2]==b[2]:continue
            pa=Primer.from_dict(first.to_dict());pb=Primer.from_dict(second.to_dict())
            for p,site in ((pa,a),(pb,b)):
                p.start,p.end,p.strand=site[:3];p.tm=site[4]
            f,r=(pa,pb) if pa.strand==1 else (pb,pa)
            try:result=PCRResult(template,f,r,f.start,f.end,r.start,r.end)
            except ValueError:continue
            total_bases+=result.size
            if total_bases>MAX_TOTAL_PRODUCT_BASES:raise ValueError('Predicted products exceed 10 million total bases; increase the match requirement or narrow the template.')
            results.append(result)
            if len(results)>1000:raise ValueError('More than 1,000 possible products; increase the minimum match.')
    return sorted(results,key=lambda r:(r.size,r.f_start,r.r_start)),tuple(len(s) for s in hits)


def preview_pcr(sequence,first,second,min_match=12):
    """Compact worker result: each product is identified by sites and sequence hash."""
    from core.sequence import Sequence
    from core.workspace_state import reference_hash
    def primer(value):
        if not isinstance(value,dict) or not isinstance(value.get('sequence'),str) or not isinstance(value.get('name'),str):raise ValueError('Invalid PCR primer input')
        return Primer(name=value['name'],sequence=value['sequence'])
    template=Sequence.from_dict(sequence);products,counts=plan_pcr(template,primer(first),primer(second),min_match)
    return dict(reference_sha256=reference_hash(template.seq),length=len(template),circular=template.is_circular,counts=counts,
        products=[dict(forward=p.fwd.to_dict(),reverse=p.rev.to_dict(),size=p.size,product_sha256=reference_hash(p.amplicon)) for p in products])


def restore_pcr_products(preview,template):
    from core.workspace_state import reference_hash
    if preview.get('reference_sha256')!=reference_hash(template.seq) or preview.get('length')!=len(template) or preview.get('circular')!=template.is_circular:raise ValueError('PCR results belong to a different reference. Run PCR again.')
    rows=preview.get('products');counts=preview.get('counts')
    if not isinstance(rows,list) or len(rows)>1000 or not isinstance(counts,(list,tuple)) or len(counts)!=2 or any(type(c) is not int or not 0<=c<=200 for c in counts):raise ValueError('Invalid PCR worker result')
    result=[];total=0
    for row in rows:
        f=Primer.from_dict(row['forward']);r=Primer.from_dict(row['reverse'])
        for p in (f,r):
            if not 8<=len(p.sequence)<=300 or set(p.sequence)-set('ACGT') or not math.isfinite(p.tm):raise ValueError('Invalid PCR binding evidence')
        product=PCRResult(template,f,r,f.start,f.end,r.start,r.end)
        for p in (f,r):
            observed=(template.seq+template.seq if template.is_circular else template.seq)[p.start:p.end]
            if p.strand==-1:observed=reverse_complement(observed)
            if observed.upper()!=p.sequence[-(p.end-p.start):]:raise ValueError('PCR site letters disagree with the current reference')
        if product.size!=row.get('size') or reference_hash(product.amplicon)!=row.get('product_sha256'):raise ValueError('PCR product evidence is inconsistent')
        total+=product.size
        if total>MAX_TOTAL_PRODUCT_BASES:raise ValueError('PCR results exceed the product sequence budget')
        result.append(product)
    return result,tuple(counts)
