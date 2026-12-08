"""Write annotations and compound locations through Biopython."""
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation

def _qualifier_values(value):
    # The INSDC writer wraps qualifier text itself. Embedded hard newlines can
    # create unindented feature-table lines that even its parser cannot reopen.
    # Normalize exported layout only; source/native annotation text is untouched.
    values=value if isinstance(value,list) else [value]
    return [' '.join(v.split()) if isinstance(v,str) else None if v is None else str(v) for v in values]

def sequence_record(seq):
    molecule='ss-DNA' if seq.file_metadata.get('strandedness')=='single' else 'DNA'
    record = SeqRecord(Seq(seq.seq), id=seq.name.replace(" ", "_") or "Untitled",
                       name=seq.name.replace(" ", "_")[:16] or "Untitled",
                       description=seq.description or seq.name)
    record.annotations.update(molecule_type=molecule, topology=seq.topology,
                              source=seq.source, comment=seq.comments)
    for feature in seq.features:
        parts = feature.parts or [[feature.start, feature.end]]
        if feature.start > feature.end and not feature.parts:
            parts = [[feature.start, len(seq)], [0, feature.end]]
        locations = [SimpleLocation(a, b, strand=feature.strand) for a, b in parts]
        location = CompoundLocation(locations) if len(locations)>1 else locations[0]
        qualifiers = {k: _qualifier_values(v) for k, v in feature.qualifiers.items()}
        if feature.name: qualifiers["label"] = _qualifier_values(feature.name)
        if feature.notes: qualifiers["note"] = _qualifier_values(feature.notes)
        record.features.append(SeqFeature(location, type=feature.type, qualifiers=qualifiers))
    from core.insdc_metadata import restore
    restore(record, seq)
    record.annotations.update(molecule_type=molecule, topology=seq.topology,
                              source=seq.source, comment=seq.comments)
    return record


def write_genbank(seq,filepath):
    from core.insdc_metadata import original_text
    original = original_text(seq)
    from core.protein import _atomic_text
    if original is not None:
        _atomic_text(filepath, original)
    else:
        from io import StringIO
        stream = StringIO()
        SeqIO.write(sequence_record(seq), stream, 'genbank')
        _atomic_text(filepath, stream.getvalue())


def write_additional(seq,filepath,fmt):
    from core.workspace_state import reference_hash
    record=sequence_record(seq)
    if fmt=='fastq':
        archive=seq.file_metadata.get('source_quality',{})
        values=archive.get('phred_quality')
        if archive.get('invalidated_by_orientation') or archive.get('sequence_sha256')!=reference_hash(seq.seq) or not isinstance(values,list) or len(values)!=len(seq):raise ValueError('FASTQ export requires matching original quality values; edited or quality-free DNA cannot invent scores')
        record.letter_annotations['phred_quality']=values
    with open(filepath,'w',encoding='utf-8') as stream:SeqIO.write(record,stream,fmt)
