"""Explicit exact-site scope for a designed primer's immutable prepared template."""
from dataclasses import dataclass
from core.designed_primer_review import primer_review
from core.sequence import Sequence
from core.primers import Primer
from core.primer_binding_review import binding_review,PrimerBindingReview


@dataclass(frozen=True)
class DesignedBindingReview:
    binding:PrimerBindingReview
    planned_tail:str
    planned_annealing:str
    minimum_match:int
    scope:str


def review_designed_binding(primer,template_name='',template_sequence='',strand=1):
    evidence=primer_review(primer,template_name,template_sequence,strand)
    if not evidence['template']:raise ValueError('No prepared template is attached to this designed primer.')
    minimum=len(evidence['annealing'])
    if not 1<=minimum<=100:raise ValueError('Exact alternate-site review supports designed annealing segments of 1–100 bases.')
    record=Primer(name=evidence['name'],sequence=evidence['full'],start=evidence['start'],end=evidence['end'],strand=evidence['strand'])
    # This ephemeral review model is never saved as document preferences. None
    # intentionally disables Tm filtering, including for short/low-Tm matches.
    model=Sequence(name=evidence['template_name'] or 'Prepared template',seq=evidence['template'],topology='linear',primers=[record],hybridization={'enabled':True,'min_match':minimum,'min_tm':None,'allow_mismatch':False,'show_5prime':False})
    scope=f'Prepared linear template only · both strands · all {minimum} planned annealing bases required · no mismatches, 5′-only sites or Tm filtering.'
    return DesignedBindingReview(binding_review(model,record),evidence['tail'],evidence['annealing'],minimum,scope)
