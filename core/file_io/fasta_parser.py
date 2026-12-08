"""Strict single-record DNA FASTA reader."""
from ..sequence import Sequence, normalize_dna

def parse_fasta(filepath):
    with open(filepath, encoding="utf-8-sig") as stream:
        return parse_fasta_text(stream.read())

def parse_fasta_text(text):
    header = None
    chunks = []
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if header is not None or chunks:
                raise ValueError("Multiple FASTA records found. Use File → Import Multiple Sequences to review and open them separately.")
            header = line[1:].strip()
        else:
            chunks.append(line)
    dna = normalize_dna("".join(chunks))
    if not dna:
        raise ValueError("The file contains no DNA sequence")
    words = (header or "Untitled").split(maxsplit=1)
    return Sequence(name=words[0], description=words[1] if len(words)>1 else "", seq=dna, topology="linear")
