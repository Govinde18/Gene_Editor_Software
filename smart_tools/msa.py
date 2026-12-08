"""Reference-anchored star DNA MSA, with explicit limits and provenance."""
from dataclasses import dataclass
from collections import Counter
from core.sequence import normalize_dna

@dataclass
class MultipleAlignment:
    names: list
    rows: list
    consensus: str
    conserved: str
    method: str = "Reference-anchored star (global affine-gap pairwise alignments)"

    def fasta(self):
        return "".join(">" + name + "\n" + "\n".join(row[i:i+80] for i in range(0,len(row),80)) + "\n"
                       for name, row in zip(self.names, self.rows))

def parse_sequences(text):
    names, sequences = [], []
    for line in text.splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith(">"):
            names.append(line[1:].strip() or f"Sequence {len(names)+1}")
            sequences.append("")
        elif sequences:
            sequences[-1] += line
        else:
            raise ValueError("Use multi-record FASTA: each DNA sequence needs a >name header")
    if not 2 <= len(names) <= 30:
        raise ValueError("Enter between 2 and 30 DNA sequences")
    sequences = [normalize_dna(sequence) for sequence in sequences]
    if not all(sequences): raise ValueError("Every FASTA record must contain DNA")
    return names, sequences

def summarize(names, rows):
    if not rows or len(set(map(len,rows))) != 1: raise ValueError("Alignment rows must have equal lengths")
    consensus, conserved = [], []
    for column in zip(*rows):
        counts = Counter(base for base in column if base in "ACGT")
        best = counts.most_common(2)
        consensus.append(best[0][0] if best and (len(best)==1 or best[0][1]>best[1][1]) else "N")
        conserved.append("*" if len(set(column))==1 and column[0] in "ACGT" else " ")
    return MultipleAlignment(names, rows, "".join(consensus), "".join(conserved))

def align_multiple(names, sequences):
    from Bio.Align import PairwiseAligner
    if len(names) != len(sequences) or not 2 <= len(sequences) <= 30:
        raise ValueError("Choose 2 to 30 named DNA sequences")
    sequences = [normalize_dna(sequence) for sequence in sequences]
    if not all(sequences): raise ValueError("Sequences cannot be empty")
    if max(map(len,sequences)) > 20_000 or sum(map(len,sequences)) > 100_000:
        raise ValueError("MSA is limited to 20,000 bases per sequence and 100,000 bases total")
    reference = sequences[0]
    if sum(len(reference)*len(query) for query in sequences[1:]) > 25_000_000:
        raise ValueError("MSA exceeds the interactive limit (25 million total pairwise cells). Use shorter sequences.")
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                             open_gap_score=-5, extend_gap_score=-0.5)
    n = len(reference)
    decomposed = [([""]*(n+1), list(reference))]
    widths = [0]*(n+1)
    for query in sequences[1:]:
        aligned = aligner.align(reference, query)[0]
        insertions, bases, pos = [""]*(n+1), ["-"]*n, 0
        for ref_base, query_base in zip(aligned[0], aligned[1]):
            if ref_base == "-": insertions[pos] += query_base
            else:
                bases[pos] = query_base
                pos += 1
        widths = [max(width,len(inserted)) for width,inserted in zip(widths,insertions)]
        decomposed.append((insertions,bases))
    if (n + sum(widths)) * len(sequences) > 200_000:
        raise ValueError("The aligned display exceeds 200,000 cells. Use shorter sequences.")
    rows = []
    for insertions, bases in decomposed:
        pieces = []
        for pos in range(n+1):
            pieces.append(insertions[pos].ljust(widths[pos], "-"))
            if pos < n: pieces.append(bases[pos])
        rows.append("".join(pieces))
    return summarize(names, rows)
