"""Small, provenance-reviewed starter library of published sequence motifs."""
from core.feature_library import FeatureLibrary

SOURCE="https://www.promega.com/-/media/files/resources/technical-references/sequencing-primers.pdf"


def published_library():
    """Versioned public INSDC annotations, separate from the short motif set."""
    from pathlib import Path
    import sys
    root=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))
    return FeatureLibrary.load(root/'third_party/common_features/published.ggefeatures')


def starter_library():
    entries=[("T7 promoter/priming motif","promoter","TAATACGACTCACTATAGGG"),
             ("SP6 promoter/priming motif","promoter","TATTTAGGTGACACTATAG"),
             ("T3 promoter/priming motif","promoter","ATTAACCCTCACTAAAGGGA"),
             ("M13 forward (-40) priming motif","primer_bind","GTTTTCCCAGTCACGAC"),
             ("M13 reverse priming motif","primer_bind","CAGGAAACAGCTATGAC")]
    library=FeatureLibrary([dict(name=name,type=kind,sequence=seq,qualifiers={"inference":"similar to DNA sequence:published priming motif","citation":SOURCE},
        notes="Published motif reviewed 2026-11-12; exact sequence identity does not establish promoter function or primer uniqueness. Source: "+SOURCE) for name,kind,seq in entries])
    library.add(dict(name='Kozak consensus sequence',type='misc_feature',sequence='GCCRCCATGG',allow_short=True,allow_ambiguity=True,
        qualifiers={'citation':'https://pubmed.ncbi.nlm.nih.gov/3313277/','inference':'similar to DNA sequence:published vertebrate translation-initiation consensus'},
        notes='Kozak 1987, Nucleic Acids Research 15:8125–8148. R permits A or G at -3 relative to ATG; the final G is +4. This is a short consensus-context match, not proof of translation initiation or expression. Review before adding.'))
    return library


def default_library():
    """Independent built-ins, avoiding identical CDS aliases and nested T7 labels."""
    published=published_library()
    has_t7=any(t['name']=='T7 promoter' and t['type']=='promoter' for t in published.templates)
    library=FeatureLibrary([t for t in starter_library().templates if not (has_t7 and t['name']=='T7 promoter/priming motif')])
    seen={(t['type'],t['sequence']) for t in library.templates}
    for template in published.templates:
        key=(template['type'],template['sequence'])
        if key not in seen:library.add(template);seen.add(key)
    return library
