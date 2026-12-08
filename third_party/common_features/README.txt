Independent common-feature catalogue, reviewed 5 December 2026

The default library contains 102 independent DNA templates: 98 published templates
before standard alias suppression, plus the reviewed short priming motifs.
No SnapGene feature database is bundled. Feature sequences and annotations come
from versioned public INSDC records or the cited published primer reference.

Each new catalogue entry retains its source accession, annotated source interval,
strand, source-file SHA-256 and citation. sources.json records the public source
receipts. Some new source files are GenBank records parsed and reserialized with
Biopython; their sequences and feature qualifiers are retained. Receipt hashes
refer to the bundled source bytes, not the HTTP response before serialization.

Reproduce the 2026-12-05 curated expansion from the bundled public records with:
  from checks.curate_vector_catalogue import expansion_templates
  expansion_templates(Path('third_party/common_features'))

The curation script lists explicit reviewed annotation boundaries. It excludes
uncertain coordinates, discontinuous features, and unrelated insert annotations.
An exact feature sequence match is evidence of identity, not proof of activity.

Protein recognition is computed independently from eligible contiguous ATG CDS
templates of at least 30 amino acids. Inconsistent protein qualifiers, programmed
exceptions, pseudogenes, internal stops and unsupported frames are excluded from
protein recognition; they remain eligible for ordinary DNA matching. Source
alternative initiation codons are currently detected through DNA matching only.

Template count is not a count of unique biological functions: different DNA
variants can represent the same protein, promoter or vector element. Detection
and the review panel distinguish DNA identity from full protein identity.

Preview.77 adds the public pEGFP-N1 CMV promoter interval (U55762.1 bases 1–589) and the Kozak 1987 consensus. See checks/curate_cmv_promoter.py and core/common_features.py. Optional installed references are read at runtime and are not stored in this distribution folder.
