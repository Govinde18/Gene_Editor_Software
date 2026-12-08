"""Selected PCR site evidence retained with a product, without the full source DNA."""
from core.primers import reverse_complement
from core.workspace_state import reference_hash


def binding_evidence(result,primer):
    length=primer.end-primer.start
    text=result.template.seq+(result.template.seq if result.template.is_circular else '')
    observed=text[primer.start:primer.end]
    if primer.strand==-1:observed=reverse_complement(observed)
    return dict(name=primer.name,ordered_oligo=primer.sequence,start=primer.start,end=primer.end,strand=primer.strand,
        annealed_length=length,prefix=primer.sequence[:-length],annealed=primer.sequence[-length:],reference=observed.upper(),tm=primer.tm)


def product_evidence(result,min_match,alternatives=1):
    result.features_in_amplicon()
    return dict(version=1,template_sha256=reference_hash(result.template.seq),template_length=len(result.template),template_circular=result.template.is_circular,
        forward=result.fwd.to_dict(),reverse=result.rev.to_dict(),template_span=result.template_span,min_match=min_match,
        feature_warnings=list(result.feature_warnings),binding_evidence=[binding_evidence(result,p) for p in (result.fwd,result.rev)],
        product_sha256=reference_hash(result.amplicon),product_length=result.size,ambiguous_product_bases=result.ambiguous_bases,compatible_products=alternatives)


def selected_evidence_text(result,min_match,alternatives=1):
    data=product_evidence(result,min_match,alternatives);lines=[f'Selected PCR proposal: {result.size:,} bp',f'Compatible products reviewed: {alternatives}; minimum 3′ match: {min_match} nt',
        'Template span: '+str(result.template_span)+' bp'+(' (across the circular origin)' if result.wraps else ''),
        'This exact-match computational proposal does not predict reaction success.','']
    for label,site in zip(('Forward','Reverse'),data['binding_evidence']):
        lines.extend([f"{label}: {site['name']} | source {site['start']+1}–{site['end']} | strand {site['strand']:+}",
            'Ordered oligo 5′→3′:  '+site['ordered_oligo'],'Unmatched 5′ prefix:  '+(site['prefix'] or '(none)'),
            'Annealed oligo 5′→3′: '+site['annealed'],'                     '+'|'*site['annealed_length'],
            'Oriented reference:  '+site['reference'],f"Annealed length: {site['annealed_length']} nt; estimated Tm: {site['tm']:.1f} °C",''])
    if result.ambiguous_bases:lines.append(f'{result.ambiguous_bases} ambiguous product bases: product GC and Tm are unavailable; no melt curve is inferred.')
    lines.extend(data['feature_warnings']);lines.extend(['','Source SHA-256: '+data['template_sha256'],'Product SHA-256: '+data['product_sha256'],
        'Full source DNA is not stored in this evidence record. Native product saves retain the supported binding evidence; FASTA retains only sequence and header.'])
    return '\n'.join(lines)
