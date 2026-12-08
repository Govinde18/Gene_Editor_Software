"""Independent, immutable binding-site evidence for read-only primer browsing."""
from dataclasses import dataclass
from .primers import reverse_complement


@dataclass(frozen=True)
class BindingSiteReview:
    start:int
    end:int
    strand:int
    kind:str
    reference:str
    oriented:str
    annealed:str=''
    prefix:str=''
    suffix:str=''
    mismatch_positions:tuple=()
    tm:object=None
    calculated:bool=False

    @property
    def coordinates(self):return self.start,self.end,self.strand


@dataclass(frozen=True)
class PrimerBindingReview:
    name:str
    oligo:str
    description:str
    reference_name:str
    reference_length:int
    primary:object
    sites:tuple
    selected_index:int
    matching_sites:int
    status:str


def binding_review(sequence,primer,selected=None):
    """Capture current explicit criteria without retaining/editing source records.

    An explicitly clicked or saved primary site is retained even when it does not
    meet current criteria. It is labelled recorded-only, never a calculated match.
    """
    if sequence is None or not any(p is primer for p in sequence.primers):
        raise ValueError('This primer is no longer available in the preview.')
    primary=(primer.start,primer.end,primer.strand) if primer.is_bound else None
    selected=selected if selected is not None else primary
    n=len(sequence)
    def evidence(coordinates,kind='recorded',length=0,tm=None,calculated=False):
        a,b,strand=coordinates
        if type(a) is not int or type(b) is not int or not 0<=a<n or not a<b<=a+n or (not sequence.is_circular and b>n):
            raise ValueError('Recorded primer site is outside this DNA.')
        if strand not in (-1,0,1):raise ValueError('Recorded primer strand is invalid.')
        reference=sequence.seq[a:min(b,n)]+(sequence.seq[:b-n] if b>n else '')
        oriented=reverse_complement(reference) if strand==-1 else reference
        annealed=prefix=suffix='';mismatches=()
        if calculated:
            annealed=primer.sequence[-length:] if kind=='3prime' else primer.sequence[:length]
            prefix=primer.sequence[:-length] if kind=='3prime' else ''
            suffix=primer.sequence[length:] if kind=='5prime' else ''
            offset=len(prefix)
            mismatches=tuple(offset+i+1 for i,(a,b) in enumerate(zip(annealed.upper(),oriented.upper())) if a!=b)
        return BindingSiteReview(a,b,strand,kind,reference,oriented,annealed,prefix,suffix,mismatches,tm,calculated)
    # Check a requested site before doing a potentially large search.
    recorded=evidence(selected) if selected is not None else None
    sites=[];matching=0;options=sequence.hybridization
    if options.get('enabled',False):
        if set(primer.sequence.upper())-set('ACGT'):
            status='Calculated sites are unavailable for ambiguous primer bases. Recorded coordinates remain available for review.'
        else:
            from .hybridization import binding_sites
            try:
                hits=binding_sites(sequence.seq,primer.sequence,sequence.is_circular,
                    options.get('min_match',12),options.get('min_tm',0.0),
                    options.get('allow_mismatch',False),options.get('show_5prime',False),options.get('min_5prime',15))
                sites=[evidence(hit[:3],hit[5],hit[3],hit[4],True) for hit in hits]
                matching=len(sites)
                status=f'{matching:,} calculated sites meet this document’s current hybridization criteria.'
            except ValueError as error:
                status='Calculated sites unavailable: '+str(error)+'. Recorded coordinates remain available for review.'
    else:
        status='Hybridization display is off. Only the recorded site is shown; enable Hybridization Parameters in the document to review calculated alternatives.'
    index=next((i for i,site in enumerate(sites) if site.coordinates==selected),-1)
    if recorded is not None and index<0:
        sites.insert(0,recorded);index=0
        if options.get('enabled',False):status+=' The displayed recorded site is included for review only; it is not a calculated match.'
    if index<0:index=0 if sites else -1
    return PrimerBindingReview(primer.name,primer.sequence,primer.description,sequence.name,n,primary,tuple(sites),index,matching,status)


def site_text(review,index):
    """Plain text with exact ordered oligo and the current snapshot site's evidence."""
    primary=f'{review.primary[0]+1:,}–{review.primary[1]:,}' if review.primary else 'No recorded primary site'
    lines=[f'Primer: {review.name}',f'Ordered oligo: 5′-{review.oligo}-3′',f'Length: {len(review.oligo):,} nt',
           f'Reference: {review.reference_name or "Untitled DNA"}']
    if not 0<=index<len(review.sites):
        lines.append('Displayed binding site: No recorded binding site')
    else:
        site=review.sites[index];region=f'{site.start+1:,}–{site.end:,}'+(' across origin' if site.end>review.reference_length else '')
        lines.append('Displayed binding site: '+region+{-1:' (reverse)',1:' (forward)'}.get(site.strand,' (unspecified strand)'))
        lines.append('Evidence: '+({'3prime':'calculated 3′-anchored match','5prime':'calculated 5′-only match; does not establish primer extension'}.get(site.kind,'recorded coordinates only; not validated against hybridization criteria')))
        if site.calculated:
            markers=''.join('|' if a.upper()==b.upper() else '^' for a,b in zip(site.annealed,site.oriented))
            label='Annealed oligo 5′→3′: '
            lines.extend(['Unmatched 5′ prefix: '+(site.prefix or '(none)'),
                'Unmatched 3′ suffix: '+(site.suffix or '(none)'),
                label+site.annealed,' '*len(label)+markers,
                'Oriented reference:'.ljust(len(label))+site.oriented,
                'Mismatch positions in ordered oligo (1-based): '+(', '.join(map(str,site.mismatch_positions)) or 'none'),
                'Annealed-segment Tm: '+(f'{site.tm:.1f} °C' if site.tm is not None else 'unavailable; no value invented'),
                'Tm defaults: 50 mM Na+, 1.5 mM Mg2+, 0.2 mM total dNTP, 500 nM total oligo.'])
        else:lines.append('Oriented reference 5′→3′: '+site.oriented)
    lines.extend(['Saved primary site: '+primary,'',review.status,
        'Reference DNA is top-strand text in the displayed site order. Browsing does not change the saved primary site.',
        'An unmatched prefix is not assumed to be a designed cloning tail. Sequence matches and Tm estimates do not establish experimental binding or specificity.',
        '', 'Description:',review.description])
    return '\n'.join(lines)
