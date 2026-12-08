"""Validated, immutable text evidence for reviewing a designed cloning primer."""
from math import isfinite
from core.primers import reverse_complement


def paired_template_contexts(primers,templates):
    """Associate forward/reverse plan pairs with explicit oriented templates."""
    if len(primers)!=2*len(templates):raise ValueError('The primer list no longer matches the selected template pairs.')
    contexts=[(str(name),str(sequence),strand) for name,sequence in templates for strand in (1,-1)]
    for primer,context in zip(primers,contexts):primer_review(primer,*context)
    return contexts


def primer_review(primer,template_name='',template_sequence='',strand=1):
    name=str(primer.name);full=str(primer.sequence);tail=str(primer.overlap_region);anneal=str(primer.annealing_region)
    if not anneal or full!=tail+anneal or len(full)>500 or set(full)-set('ACGT'):
        raise ValueError('The designed primer does not have a valid tail plus annealing segment.')
    values=(float(primer.tm_annealing),float(primer.tm_full))
    if not all(isfinite(v) for v in values):raise ValueError('Primer temperature estimates are invalid.')
    reference='';start=end=None
    if template_sequence:
        if strand not in (-1,1) or set(template_sequence)-set('ACGT') or len(anneal)>len(template_sequence):raise ValueError('The selected primer template is invalid.')
        start=0 if strand==1 else len(template_sequence)-len(anneal);end=start+len(anneal)
        reference=template_sequence[start:end]
        if (reference if strand==1 else reverse_complement(reference))!=anneal:
            raise ValueError('The designed annealing segment no longer matches the selected template end.')
    lines=[f'Primer: {name}',f'Ordered oligo (5′→3′): {full}',f'Total length: {len(full)} nt',
        f'Added 5′ tail ({len(tail)} nt): '+(tail or 'None'),f'Template-binding segment (5′→3′; {len(anneal)} nt): {anneal}',
        f'Annealing-segment Tm estimate: {values[0]:.1f} °C',f'Full-oligo Tm estimate: {values[1]:.1f} °C',
        'Full-oligo Tm includes added tail bases; it is not the initial template-annealing temperature.']
    if template_sequence:
        lines += [f'Template: {template_name or "Selected template"} ({len(template_sequence):,} bp)',
          f'Binding region in this prepared/oriented template: {start+1:,}–{end:,} ({"forward" if strand==1 else "reverse"})',
          f'Top-strand reference DNA: {reference}',
          'Coordinates refer to the selected/oriented template, including vector opening, rather than original source-file numbering.']
    else:lines.append('No template-coordinate evidence is attached to this primer review.')
    lines += ['Exact terminal sequence match describes this planned PCR primer, not specificity, reaction yield or experimental success.']
    return dict(name=name,full=full,tail=tail,annealing=anneal,tm_annealing=values[0],tm_full=values[1],template_name=str(template_name),template=str(template_sequence),strand=strand,start=start,end=end,reference=reference,details='\n'.join(lines))
