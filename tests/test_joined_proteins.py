"""Joined protein domains retain residues, uncertain bounds and native evidence."""
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from dataclasses import replace
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation,CompoundLocation,BeforePosition,AfterPosition
from core.protein import ProteinRecord,protein_from_record,save_protein,read_protein,export_protein_genpept
from core.protein_locations import feature_parts,location_text,biopython_location,parse_segments


def joined_record():
    record=SeqRecord(Seq('MKKLLAVVAGHDEK'),id='SYNTHETIC.1',description='Synthetic joined domain')
    record.annotations['molecule_type']='protein'
    location=CompoundLocation([SimpleLocation(BeforePosition(1),4),SimpleLocation(8,AfterPosition(12))])
    record.features=[SeqFeature(location,type='Region',qualifiers={'region_name':['Joined domain'],'note':['synthetic evidence']})]
    return record


class JoinedProteinTests(unittest.TestCase):
    def test_import_preserves_segments_and_uncertainty(self):
        record=protein_from_record(joined_record());feature=record.features[0]
        self.assertEqual(feature_parts(feature),[[1,4],[8,12]])
        self.assertEqual(location_text(feature,record.sequence),'join(<2..4,9..>12)')
        location=biopython_location(feature,record.sequence)
        self.assertEqual(type(location.parts[0].start).__name__,'BeforePosition');self.assertEqual(type(location.parts[1].end).__name__,'AfterPosition')
    def test_native_and_genpept_roundtrip_keep_joined_domains(self):
        record=protein_from_record(joined_record())
        with TemporaryDirectory() as folder:
            native=Path(folder)/'joined.ggp';save_protein(record,native);restored=read_protein(native)
            self.assertEqual(restored,record)
            gp=Path(folder)/'joined.gp';export_protein_genpept(restored,gp);again=read_protein(gp)
            self.assertEqual(feature_parts(again.features[0]),[[1,4],[8,12]])
            self.assertEqual(location_text(again.features[0],again.sequence),'join(<2..4,9..>12)')
    def test_changed_coordinates_do_not_restore_archived_bounds(self):
        record=protein_from_record(joined_record());f=dict(record.features[0],start=2,parts=[[2,4],[8,12]])
        changed=replace(record,features=[f]);location=biopython_location(changed.features[0],changed.sequence)
        self.assertEqual(type(location.parts[0].start).__name__,'ExactPosition')
        self.assertEqual(type(location.parts[1].end).__name__,'ExactPosition')
    def test_changed_bases_and_order_invalidate_old_location(self):
        record=protein_from_record(joined_record());changed=replace(record,sequence='A'+record.sequence[1:])
        self.assertEqual(type(biopython_location(changed.features[0],changed.sequence).parts[0].start).__name__,'ExactPosition')
        feature=dict(record.features[0],location_operator='order')
        self.assertEqual(biopython_location(feature,record.sequence).operator,'order')
    def test_invalid_or_overlapping_segments_are_rejected(self):
        for parts in ([[1,5],[4,9]],[[1,4],[8,20]],[[3,3]],[[True,4]],[[1,4],[1,4]],''):
            with self.subTest(parts=parts),self.assertRaises(ValueError):ProteinRecord(sequence='M'*14,features=[dict(name='bad',start=1,end=12,parts=parts)])
        for text in ('0–4','3–2','1–4; 4–6','1-4;;8-9','1..20'):
            with self.subTest(text=text),self.assertRaises(ValueError):parse_segments(text,14)
    def test_segment_order_is_retained_and_legacy_single_domains_load(self):
        record=ProteinRecord(sequence='M'*20,features=[dict(name='ordered',start=1,end=18,parts=[[12,18],[1,4]],location_operator='order')])
        self.assertEqual(feature_parts(record.features[0]),[[12,18],[1,4]])
        legacy=ProteinRecord(sequence='M'*20,features=[dict(name='legacy',start=1,end=4)])
        self.assertEqual(location_text(legacy.features[0]),'2–4')
    def test_remote_and_malformed_archives_are_rejected(self):
        record=joined_record();record.features[0].location=SimpleLocation(1,4,ref='OTHER')
        with self.assertRaisesRegex(ValueError,'remote'):protein_from_record(record)
        native=protein_from_record(joined_record());feature=dict(native.features[0]);feature['source_location']=dict(feature['source_location'],text='not-a-location')
        with self.assertRaisesRegex(ValueError,'location expression'):replace(native,features=[feature])


if __name__=='__main__':unittest.main()
