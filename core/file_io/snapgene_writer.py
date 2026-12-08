"""SnapGene .dna binary writer (TLV packets).

Packets written, in order:
  0x09  header      "SnapGene" + seq type (1 = DNA) + export/import version
  0x00  DNA         flags byte + ASCII sequence
  0x0A  Features    XML (<Features><Feature><Segment range= color=/><Q><V/></Q>…)
  0x05  Primers     XML (<Primers><Primer sequence= name=><BindingSite location= boundStrand=/>)
  0x06  Notes       XML (<Notes><CustomMapLabel/><Description/>…)

The Notes packet is written with type 0x06, which is what SnapGene itself
uses; the parser also accepts 0x08 for files produced by other tools.
"""

from __future__ import annotations
import struct
import time
import uuid
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape

from ..sequence import Sequence


def _packet(ptype: int, payload: bytes) -> bytes:
    return bytes([ptype]) + struct.pack(">I", len(payload)) + payload


def _header_packet() -> bytes:
    # 8-byte magic, uint16 sequence type (1 = DNA), uint16 export version, uint16 import version
    return _packet(0x09, b"SnapGene" + struct.pack(">HHH", 1, 14, 14))


def _dna_packet(seq: Sequence) -> bytes:
    # bit0 circular, bit1 double-stranded, bits 2-4 methylation flags (dam/dcm/EcoKI)
    flags = 0 if seq.file_metadata.get('strandedness')=='single' else 0x02
    if seq.is_circular:
        flags |= 0x01
    return _packet(0x00, bytes([flags]) + seq.seq.upper().encode("ascii", errors="replace"))


def _features_xml(seq: Sequence) -> str:
    root = ET.Element("Features", {"nextValidID": str(len(seq.features))})
    for i, f in enumerate(seq.features):
        attrs = {
            "recentID": str(i),
            "name": f.name or f.type,
            "directionality": "2" if f.strand == -1 else "1",
            "type": f.type or "misc_feature",
            "allowSegmentOverlaps": "0",
            "consecutiveTranslationNumbering": "1",
        }
        if not f.visible:
            attrs["visible"] = "0"
        fe = ET.SubElement(root, "Feature", attrs)
        for start, end in (f.parts or [[f.start, f.end]]):
            ET.SubElement(fe, "Segment", {
                "range": f"{start + 1}-{end}", "color": f.color or "#7f8c8d", "type": "standard"})
        quals = dict(f.qualifiers)
        if f.notes and "note" not in quals:
            quals["note"] = f.notes
        if f.name and "label" not in quals:
            quals["label"] = f.name
        for k, v in quals.items():
            q = ET.SubElement(fe, "Q", {"name": str(k)})
            for item in v if isinstance(v,list) else [v]:ET.SubElement(q, "V", {"text": str(item)})
    return ET.tostring(root, encoding="unicode")


def _primers_xml(seq: Sequence) -> str:
    root = ET.Element("Primers", {"nextValidID": str(len(seq.primers))})
    for i, p in enumerate(seq.primers):
        pe = ET.SubElement(root, "Primer", {
            "recentID": str(i),
            "name": p.name,
            "sequence": p.sequence.upper(),
            "description": p.description or "",
        })
        if p.is_bound:
            bs = ET.SubElement(pe, "BindingSite", {
                "location": f"{p.start + 1}-{p.end}",
                "boundStrand": "1" if p.strand == -1 else "0",
                "annealedBases": p.sequence.upper(),
                "meltingTemperature": f"{p.tm:.0f}" if p.tm else "0",
                "simplified": "1",
            })
            ET.SubElement(bs, "Component", {
                "hybridizedRange": f"{p.start + 1}-{p.end}",
                "bases": p.sequence.upper(),
            })
    return ET.tostring(root, encoding="unicode")


def _notes_xml(seq: Sequence) -> str:
    now = time.strftime("%Y.%m.%d", time.gmtime())
    parts = ["<Notes>",
             f"<UUID>{uuid.uuid4()}</UUID>",
             "<Type>Synthetic</Type>",
             f"<CustomMapLabel>{escape(seq.name or 'Untitled')}</CustomMapLabel>",
             f"<Description>{escape(seq.description or '')}</Description>",
             f"<Comments>{escape(seq.comments or '')}</Comments>",
             f"<Organism>{escape(seq.source or '')}</Organism>",
             f'<Created UTC="{time.strftime("%H:%M:%S", time.gmtime())}">{now}</Created>',
             f'<LastModified UTC="{time.strftime("%H:%M:%S", time.gmtime())}">{now}</LastModified>',
             "<SequenceClass>UNA</SequenceClass>",
             "</Notes>"]
    return "".join(parts)


def encode_snapgene(seq: Sequence) -> bytes:
    from core.compatibility import unchanged_snapgene
    original=unchanged_snapgene(seq)
    if original is not None:return original
    out = bytearray()
    out += _header_packet()
    out += _dna_packet(seq)
    out += _packet(0x0A, _features_xml(seq).encode("utf-8"))
    out += _packet(0x05, _primers_xml(seq).encode("utf-8"))
    out += _packet(0x06, _notes_xml(seq).encode("utf-8"))
    return bytes(out)


def write_snapgene(seq: Sequence, filepath: str):
    with open(filepath, "wb") as fh:
        fh.write(encode_snapgene(seq))
