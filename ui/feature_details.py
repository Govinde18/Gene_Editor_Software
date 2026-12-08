"""Literal feature detail text for read-only inline annotation records."""
from html import escape
from core.feature_summary import feature_summary


def card_text(sequence,feature,mono_family='Consolas',dim_color='#777777'):
    def literal(value,limit=None):
        text=str(value)
        if limit is not None and len(text)>limit:text=text[:limit]+'…'
        return escape(text).replace('\n','<br>')
    title=feature.label
    if isinstance(title,(list,tuple)):title=title[0] if title else feature.type
    title=str(title or feature.type)
    lines=[f'<b>Type:</b> {literal(feature.type)}']
    try:
        if sequence is None:raise ValueError('No reference DNA is open')
        data=feature_summary(sequence,feature)
        lines.append(f'<b>Regions:</b> {literal(data["region_text"])} ({data["length"]:,} bp)')
        strand={1:'Forward (+)',-1:'Reverse (−)'}.get(feature.strand,'Unspecified')
        lines.append(f'<b>Strand:</b> {strand}')
        lines.append(f'<b>GC:</b> {data["gc"]:.1f}%' if data['gc'] is not None else '<b>GC:</b> Not calculated in this compact summary')
        if data['translation_review']:lines.append('<b>Translation requires review:</b> '+literal(data['translation_review']))
        elif data['amino_symbols'] is not None:
            amino='symbol' if data['amino_symbols']==1 else 'symbols'
            stop='codon' if data['stop_codons']==1 else 'codons'
            lines.append(f'<b>Translation:</b> {data["amino_symbols"]:,} amino-acid {amino} · {data["stop_codons"]:,} stop {stop}')
        if data['translation']:
            translated=data['translation'][:1200]+('…' if len(data['translation'])>1200 else '')
            lines.append(f'<span style="font-family:{escape(mono_family,quote=True)}">{literal(translated)}</span>')
        preview=literal(data['preview'])+('…' if data['preview_truncated'] else '')
        lines.append(f'<span style="font-family:{escape(mono_family,quote=True)}; color:{escape(dim_color,quote=True)}">{preview}</span>')
    except (ValueError,TypeError,IndexError) as error:lines.append('<b>Location unavailable:</b> '+literal(error))
    if feature.notes:lines.append('<b>Notes:</b> '+literal(feature.notes,600))
    for key,value in list(feature.qualifiers.items())[:6]:
        if key not in ('label','note'):lines.append(f'<b>{literal(key,100)}:</b> {literal(value,300)}')
    return title,'<br>'.join(lines)
