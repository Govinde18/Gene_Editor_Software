"""Bounded multi-record import, independent of document saving."""
from pathlib import Path
from io import StringIO
from Bio import SeqIO
from core.sequence import Sequence,normalize_dna
from core.file_io.genbank_parser import sequence_from_record

MAX_RECORDS=100
MAX_TOTAL_BASES=1_000_000
MAX_RECORD_BASES=200_000


def read_collection(path):
    path=Path(path)
    if path.stat().st_size>20_000_000:
        raise ValueError("Collection files must be smaller than 20 MB.")
    text=path.read_text(encoding="utf-8-sig")
    fmt="genbank" if text.lstrip().startswith("LOCUS") else "fasta"
    if fmt=="fasta" and not text.lstrip().startswith(">"):
        raise ValueError("Choose a FASTA file with record headers or a GenBank file.")
    sequences=[];total=0
    for index,record in enumerate(SeqIO.parse(StringIO(text),fmt),1):
        if index>MAX_RECORDS:raise ValueError("Import at most 100 records per collection.")
        try:
            molecule=record.annotations.get("molecule_type","").upper()
            if molecule and "DNA" not in molecule:raise ValueError("Only DNA records are supported")
            dna=normalize_dna(str(record.seq))
            if not dna:raise ValueError("No DNA sequence")
            if len(dna)>MAX_RECORD_BASES:raise ValueError("Each record is limited to 200,000 bases")
            total+=len(dna)
            if total>MAX_TOTAL_BASES:raise ValueError("The collection is limited to 1,000,000 total bases")
            if fmt=="genbank":sequence=sequence_from_record(record)
            else:
                description=record.description.split(maxsplit=1)
                sequence=Sequence(name=record.id,seq=dna,topology="linear",
                    description=description[1] if len(description)>1 else "")
            sequences.append(sequence)
        except (ValueError,TypeError) as error:
            raise ValueError(f"Record {index} ({record.id}): {error}") from error
    if not sequences:raise ValueError("No DNA records were found.")
    return sequences
