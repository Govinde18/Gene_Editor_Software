"""NCBI genetic-code definitions from Biopython, excluding context-dependent stops."""
from functools import lru_cache
from types import MappingProxyType


@lru_cache(maxsize=40)
def genetic_code(table_id=1):
    from Bio.Data import CodonTable
    try:table=CodonTable.unambiguous_dna_by_id[int(table_id)]
    except (KeyError,ValueError,TypeError):raise ValueError(f"Unsupported genetic code: {table_id}")
    if set(table.stop_codons)&set(table.forward_table):
        raise ValueError(f"Genetic code {table_id} has context-dependent stop codons and is not supported")
    mapping=dict(table.forward_table);mapping.update({codon:"*" for codon in table.stop_codons})
    return MappingProxyType(mapping),frozenset(table.start_codons),frozenset(table.stop_codons)


def available_genetic_codes():
    from Bio.Data import CodonTable
    result=[]
    for table_id,table in sorted(CodonTable.unambiguous_dna_by_id.items()):
        try:genetic_code(table_id)
        except ValueError:continue
        result.append((table_id,table.names[0]))
    return result
