"""Exact translated CDS recognition, with independent DNA/protein evidence."""
from Bio.Seq import Seq
from .sequence import COMPLEMENT


def _value(qualifiers,key,default):
    value=qualifiers.get(key,default)
    return value[0] if isinstance(value,list) and value else value


def coding_reference(template):
    """Only contiguous, unambiguous ATG CDSs without programmed exceptions.

    Alternative initiators remain eligible for DNA detection. A protein match
    must not silently reinterpret a source start, frame or translation exception.
    """
    q=template['qualifiers'];dna=template['sequence']
    if template['type']!='CDS' or len(dna)<90 or len(dna)%3 or not dna.startswith('ATG'):return None
    if any(key in q for key in ('transl_except','ribosomal_slippage','pseudo','pseudogene')):return None
    try:
        if int(_value(q,'codon_start',1))!=1:return None
        table=int(_value(q,'transl_table',1));translated=str(Seq(dna).translate(table=table))
    except (ValueError,KeyError,TypeError):return None
    protein=translated[:-1] if translated.endswith('*') else translated
    if len(protein)<30 or '*' in protein or 'X' in protein:return None
    annotated=_value(q,'translation',protein)
    if annotated!=protein:return None
    return protein,table,translated.endswith('*')


def protein_hits(sequence,templates):
    """Yield all complete protein hits; coordinates refer to original DNA."""
    n=len(sequence);references=[(t,coding_reference(t)) for t in templates]
    references=[(t,r) for t,r in references if r is not None and len(r[0])*3<=n]
    if not references:return
    max_span=max(len(t['sequence']) for t,r in references)
    tracks={};oriented={1:sequence.seq,-1:sequence.seq.translate(COMPLEMENT)[::-1]}
    for template,(protein,table,source_stop) in references:
        for strand in (1,-1):
            text=oriented[strand]
            if sequence.is_circular:text+=text[:min(n-1,max_span-1)]
            if (table,strand) not in tracks:
                tracks[table,strand]=[str(Seq(text[frame:frame+(len(text)-frame)//3*3]).translate(table=table)) for frame in range(3)]
            for frame,track in enumerate(tracks[table,strand]):
                hit=track.find(protein)
                while hit>=0:
                    pos=frame+hit*3;span=len(protein)*3
                    stop=track[hit+len(protein):hit+len(protein)+1]=='*'
                    if source_stop and stop:span+=3
                    if pos<n and span<=n and pos+span<=len(text):
                        start=pos if strand>0 else (n-pos-span)%n
                        target=text[pos:pos+span];ref=template['sequence'][:span]
                        identity=sum(a==b for a,b in zip(target,ref))/span
                        yield template,start,start+span,strand,identity,span/len(template['sequence']),protein,table,source_stop and not stop
                    hit=track.find(protein,hit+1)
