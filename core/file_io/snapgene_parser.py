"""SnapGene .dna file parser.

.dna files are binary with TLV-style packets:
  1 byte  packet type
  4 bytes big-endian uint32 length
  N bytes payload (XML or raw)

Packet types handled:
  0x09  file header ("SnapGene" magic, sequence type, versions)
  0x00  DNA sequence (1 flags byte + ASCII bases)
  0x0A  Features XML
  0x05  Primers XML   (<Primers><Primer sequence= name=><BindingSite location= boundStrand=/>)
  0x06  Notes XML     (some writers use 0x08; both are accepted)
  0x08  Additional sequence properties / notes (accepted as notes when it parses)
"""

from __future__ import annotations
import struct
import xml.etree.ElementTree as ET

from ..sequence import Sequence
from ..features import Feature, FEATURE_COLORS
from ..primers import Primer


def parse_snapgene(filepath: str) -> Sequence:
    with open(filepath, "rb") as fh:
        data = fh.read()
    return decode_snapgene(data)


def decode_snapgene(data: bytes) -> Sequence:
    seq = Sequence()
    pos = 0
    n = len(data)
    dna_found = False
    packet_types=[]

    if n < 19 or data[0] != 9 or data[5:13] != b"SnapGene":
        raise ValueError("Invalid SnapGene file header")
    while pos + 5 <= n:
        ptype = data[pos]
        packet_types.append(ptype)
        plen = struct.unpack(">I", data[pos + 1: pos + 5])[0]
        pos += 5
        if pos + plen > n:
            raise ValueError("Truncated SnapGene packet")
        payload = data[pos: pos + plen]
        pos += plen

        if ptype == 0x00:
            dna_found = True
            _parse_dna_packet(payload, seq)
        elif ptype == 0x0A:
            _parse_features_packet(payload, seq)
        elif ptype == 0x05:
            _parse_primers_packet(payload, seq)
        elif ptype in (0x06, 0x08):
            _parse_notes_packet(payload, seq)
        # other packet types (history, alignments, …) are ignored

    if pos != n:
        raise ValueError("Truncated SnapGene packet header")
    if not dna_found:
        raise ValueError("No DNA packet found in file (not a SnapGene .dna file?)")
    from core.compatibility import archive_snapgene
    archive_snapgene(seq,data,packet_types)
    return seq


# --------------------------------------------------------------------------- #
def _parse_dna_packet(payload: bytes, seq: Sequence):
    if not payload:
        return
    flags = payload[0]
    seq.topology = "circular" if (flags & 0x01) else "linear"
    seq.file_metadata['strandedness']='double' if flags & 0x02 else 'single'
    seq.seq = payload[1:].decode("ascii", errors="replace").upper()


def _xml(payload: bytes):
    try:
        return ET.fromstring(payload.decode("utf-8", errors="replace"))
    except ET.ParseError:
        return None


def _parse_range(text: str):
    a, b = text.split("-")
    return int(a) - 1, int(b)


def _parse_features_packet(payload: bytes, seq: Sequence):
    root = _xml(payload)
    if root is None:
        return

    for feat_el in root.iter("Feature"):
        name = feat_el.get("name", "")
        ftype = feat_el.get("type", "misc_feature")
        directionality = feat_el.get("directionality", "1")
        strand = -1 if directionality == "2" else 1
        visible = feat_el.get("visible", "1") != "0"

        segments = feat_el.findall("Segment")
        if not segments:
            continue
        starts, ends, color = [], [], feat_el.get("color")
        for seg in segments:
            try:
                s, e = _parse_range(seg.get("range", "1-1"))
            except (ValueError, IndexError):
                continue
            starts.append(s)
            ends.append(e)
            if not color:
                color = seg.get("color")
        if not starts:
            continue
        start, end = min(starts), max(ends)

        qualifiers = {}
        for q in feat_el.findall("Q"):
            key = q.get("name", "")
            values=[v.get('text',v.get('predef',v.get('int',''))) for v in q.findall('V')]
            if values:qualifiers[key]=values[0] if len(values)==1 else values
        notes = qualifiers.get("note", "")
        if isinstance(notes,list):notes='\n'.join(notes)

        if not color:
            color = FEATURE_COLORS.get(ftype, FEATURE_COLORS["default"])

        seq.features.append(Feature(
            name=name, type=ftype, start=start, end=end, strand=strand,
            qualifiers=qualifiers, color=color, visible=visible, notes=notes,
            parts=[[a, b] for a, b in zip(starts, ends)] if len(starts)>1 else [],
        ))


def _parse_primers_packet(payload: bytes, seq: Sequence):
    root = _xml(payload)
    if root is None:
        return

    for primer_el in root.iter("Primer"):
        sequence = (primer_el.get("sequence") or "").upper().strip()
        if not sequence:
            continue
        name = primer_el.get("name", "Primer")
        description = primer_el.get("description", "")
        primer = Primer(name=name, sequence=sequence, description=description)

        site = primer_el.find("BindingSite")
        if site is not None:
            loc = site.get("location", "")
            try:
                start, end = _parse_range(loc)
                primer.start, primer.end = start, end
            except (ValueError, IndexError):
                pass
            bound = site.get("boundStrand", "0")
            # boundStrand="0": primer binds the bottom strand (reads along the top -> forward)
            primer.strand = -1 if bound == "1" else 1
            try:
                primer.tm = float(site.get("meltingTemperature", "0") or 0)
            except ValueError:
                pass
        seq.primers.append(primer)


def _parse_notes_packet(payload: bytes, seq: Sequence):
    root = _xml(payload)
    if root is None:
        return
    el = root.find("CustomMapLabel")
    if el is not None and el.text:
        seq.name = el.text.strip()
    el = root.find("Description")
    if el is not None and el.text:
        seq.description = el.text.strip()
    el = root.find("Comments")
    if el is not None and el.text:
        seq.comments = el.text.strip()
    el = root.find("Organism")
    if el is not None and el.text:
        seq.source = el.text.strip()
