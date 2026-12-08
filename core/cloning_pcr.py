"""Literal, reviewed primer preparation shared by cloning controls."""
from core.sequence import Sequence
from core.primers import Primer
from core.features import Feature
from core.pcr_plan import plan_pcr
from core.pcr_evidence import product_evidence, selected_evidence_text
from core.chemistry import pcr_chemistry


def prepare_cloning_pcr(template, values):
    """Return the explicitly selected site pair, retaining each oligo once.

    An empty pair requests automatic primer design elsewhere in the workflow.
    Multiple products require a stored site-pair choice, never a largest-product
    or first-hit guess. Sequences are validated by plan_pcr without stripping
    ambiguous bases or punctuation.
    """
    sequences=[v.strip().upper() for v in values.get('sequences', ['', ''])]
    if not any(sequences):return None, []
    if len(sequences)!=2 or not all(sequences):raise ValueError('Please specify two primers.')
    names=values.get('names', ['Fragment.FOR', 'Fragment.REV'])
    primers=[Primer(name=names[i] or ('Primer '+str(i+1)),sequence=s) for i,s in enumerate(sequences)]
    products,_=plan_pcr(template,*primers,min_match=12)
    if not products:raise ValueError('No inward-facing PCR product. Check the primers’ 3′ matching regions (minimum 12 bases).')
    def key(p):return [p.f_start,p.f_end,p.r_start,p.r_end]
    selected=next((p for p in products if key(p)==values.get('sites')),None)
    if selected is None and len(products)==1:selected=products[0]
    if selected is None:return None,products
    r=selected
    s=Sequence(name=template.name+'_PCR',seq=r.amplicon,topology='linear')
    s.features=r.features_in_amplicon()
    s.file_metadata['pcr_review']=product_evidence(r,12,len(products))
    s.comments=selected_evidence_text(r,12,len(products))
    s.chemistry=pcr_chemistry()
    phosphates=values.get('phosphorylated',[False,False])
    # plan_pcr accepts either input order; phosphate follows the actual oligo.
    for side,p,start,end,strand in [('left',r.fwd,0,len(r.fwd.sequence),1),('right',r.rev,r.size-len(r.rev.sequence),r.size,-1)]:
        index=next(i for i,q in enumerate(primers) if q.sequence==p.sequence and q.name==p.name)
        s.chemistry[side+'_phosphate']='yes' if phosphates[index] else 'no'
        s.primers.append(Primer(name=p.name,sequence=p.sequence,start=start,end=end,strand=strand))
        s.features.append(Feature(name=p.name,type='primer_bind',start=start,end=end,strand=strand))
    return s,products
