"""ORF finder."""

from __future__ import annotations
from dataclasses import dataclass

COMPLEMENT = str.maketrans("ACGT", "TGCA")
STOP_CODONS = {"TAA", "TAG", "TGA"}
START_CODON = "ATG"


def _rc(seq: str) -> str:
    return seq.upper().translate(COMPLEMENT)[::-1]


@dataclass
class ORF:
    start: int
    end: int
    strand: int
    frame: int
    length: int
    sequence: str
    protein: str


class ORFFinder:
    def __init__(self, min_length: int = 100,table_id=1,alternative_starts=False):
        self.min_length = min_length  # nucleotides
        self.table_id,self.alternative_starts=table_id,alternative_starts

    def find_orfs(self, seq: str, circular: bool = False) -> list[ORF]:
        from .sequence_tracks import find_orfs_top_coordinates
        return sorted(find_orfs_top_coordinates(seq,circular,self.min_length,self.table_id,self.alternative_starts),key=lambda item:-item.length)

    def _scan(self, seq: str, strand: int, frame: int, circular: bool) -> list[ORF]:
        orfs = []
        n = len(seq)
        i = frame
        start = None
        while i + 3 <= n:
            codon = seq[i:i + 3]
            if codon == START_CODON and start is None:
                start = i
            elif codon in STOP_CODONS and start is not None:
                length = i + 3 - start
                if length >= self.min_length:
                    sub = seq[start:i + 3]
                    orfs.append(ORF(
                        start=start,
                        end=i + 3,
                        strand=strand,
                        frame=frame + 1,
                        length=length,
                        sequence=sub,
                        protein=translate(sub),
                    ))
                start = None
            i += 3
        return orfs


CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate(seq: str) -> str:
    seq = seq.upper()
    protein = []
    for i in range(0, len(seq) - 2, 3):
        aa = CODON_TABLE.get(seq[i:i+3], "?")
        if aa == "*":
            break
        protein.append(aa)
    return "".join(protein)
