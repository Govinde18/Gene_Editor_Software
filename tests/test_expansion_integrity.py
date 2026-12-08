"""Synthetic regression checks for the expanded evidence and compatibility workflows."""
import random
import struct
import unittest
from dataclasses import asdict
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation, BeforePosition, AfterPosition, Reference
from core.sequence import Sequence
from core.features import Feature


def dna(n=180):
    randomizer=random.Random(108)
    return ''.join(randomizer.choice('ACGT') for _ in range(n))


class CompatibilityTests(unittest.TestCase):
    def record(self):
        record=SeqRecord(Seq(dna()),id='TEST123.2',name='TEST123',description='Synthetic metadata fixture')
        ref=Reference();ref.authors='Test, A.';ref.title='Synthetic fixture';ref.journal='Unpublished'
        record.annotations=dict(molecule_type='DNA',topology='circular',organism='Synthetic construct',taxonomy=['other sequences'],date='01-JAN-2020',references=[ref])
        record.dbxrefs=['BioProject:PRJNA000000']
        record.features=[SeqFeature(SimpleLocation(BeforePosition(3),AfterPosition(36),strand=-1),type='CDS',qualifiers={'label':['test'],'note':['retained']})]
        return record
    def test_metadata_and_uncertain_positions_survive_annotation_edit(self):
        from core.file_io.genbank_parser import sequence_from_record
        from core.file_io.genbank_writer import sequence_record
        source=self.record();document=sequence_from_record(source);document.features[0].notes='updated'
        result=sequence_record(document)
        self.assertEqual(result.id,'TEST123.2');self.assertEqual(result.dbxrefs,source.dbxrefs)
        self.assertEqual(result.annotations['organism'],'Synthetic construct')
        self.assertEqual(result.annotations['references'][0].title,'Synthetic fixture')
        self.assertIsInstance(result.features[0].location.start,BeforePosition)
        self.assertIsInstance(result.features[0].location.end,AfterPosition)
        self.assertEqual(result.features[0].qualifiers['note'],['updated'])
    def test_original_text_and_native_roundtrip(self):
        from core.file_io.genbank_parser import parse_genbank_text
        from core.file_io.genbank_writer import write_genbank
        out=StringIO();SeqIO.write(self.record(),out,'genbank');text=out.getvalue()
        document=Sequence.from_dict(parse_genbank_text(text).to_dict())
        with TemporaryDirectory() as folder:
            target=Path(folder)/'fixture.gb';write_genbank(document,target)
            self.assertEqual(target.read_text(),text)
    def test_coordinate_edits_do_not_reapply_uncertainty(self):
        from core.file_io.genbank_parser import sequence_from_record
        from core.file_io.genbank_writer import sequence_record
        document=sequence_from_record(self.record());document.features[0].start=4
        self.assertEqual(type(sequence_record(document).features[0].location.start).__name__,'ExactPosition')
        document=sequence_from_record(self.record());document.seq='T'+document.seq[1:]
        self.assertEqual(type(sequence_record(document).features[0].location.start).__name__,'ExactPosition')

    def test_mixed_strand_source_does_not_invent_a_translation(self):
        from Bio.SeqFeature import CompoundLocation
        from core.file_io.genbank_parser import sequence_from_record
        from smart_tools.sequence_tracks import feature_translation_cells
        record=self.record();record.features[0].location=CompoundLocation([SimpleLocation(3,12,strand=1),SimpleLocation(24,36,strand=-1)])
        document=sequence_from_record(record);warnings=[]
        self.assertEqual(feature_translation_cells(document,warnings=warnings),[]);self.assertIn('Mixed-strand',warnings[0])


class TraceTests(unittest.TestCase):
    def test_edit_roundtrip_retains_raw_evidence_and_clears_corrected_quality(self):
        from core.chromatogram import Chromatogram,correct_call,delete_calls,save_chromatogram,load_chromatogram
        trace=Chromatogram('fixture','ACGT',[1,3,5,7],[30]*4,{b:list(range(10)) for b in 'ACGT'})
        corrected=delete_calls(correct_call(trace,1,'T'),2,3)
        self.assertEqual(corrected.sequence,'ATT');self.assertEqual(corrected.qualities,[30,None,30]);self.assertEqual(corrected.channels,trace.channels)
        self.assertEqual(trace.sequence,'ACGT')
        with TemporaryDirectory() as folder:
            path=Path(folder)/'trace.ggetrace';save_chromatogram(corrected,path)
            self.assertEqual(asdict(load_chromatogram(path)),asdict(corrected))
    def test_scf_two_and_three_decode_same_amplitudes_without_invented_phred(self):
        from core.chromatogram import load_scf
        channels={b:[1+i,4+i,9+i,16+i] for i,b in enumerate('ACGT')}
        for version in (b'2.00',b'3.00'):
            header=bytearray(128);header[:4]=b'.scf';struct.pack_into('>8I',header,4,4,128,2,0,0,144,0,0);header[36:40]=version;struct.pack_into('>I',header,40,1)
            if version.startswith(b'2'):
                samples=bytes(channels[b][i] for i in range(4) for b in 'ACGT')
                bases=struct.pack('>I4Bc3x',1,30,1,2,3,b'A')+struct.pack('>I4Bc3x',3,1,30,2,3,b'C')
            else:
                values=[]
                for b in 'ACGT':
                    row=channels[b][:]
                    for _ in range(2):row=[row[0]]+[(row[i]-row[i-1])%256 for i in range(1,4)]
                    values.extend(row)
                samples=bytes(values);bases=struct.pack('>2I',1,3)+bytes([30,1,1,30,2,2,3,3])+b'AC'+bytes(6)
            with TemporaryDirectory() as folder:
                path=Path(folder)/'fixture.scf';path.write_bytes(header+samples+bases);trace=load_scf(path)
                self.assertEqual(trace.channels,channels);self.assertEqual(trace.sequence,'AC');self.assertEqual(trace.peaks,[1,3]);self.assertEqual(trace.qualities,[])
    def test_trace_recovery_decodes_raw_channels(self):
        from core.chromatogram import Chromatogram
        from core.recovery import decode_recovery
        trace=Chromatogram('fixture','AC',[1,3],[],{b:list(range(5)) for b in 'ACGT'})
        result=decode_recovery(dict(format='govinde-recovery',version=1,kind='trace',payload=asdict(trace)))
        self.assertEqual(asdict(result),asdict(trace))


class EvidenceTests(unittest.TestCase):
    def test_origin_crossing_read_has_original_reference_depth(self):
        from smart_tools.coverage import review_reads
        ref=dna();read=ref[-35:]+ref[:35]
        result=review_reads(ref,['junction'],[read],circular=True)
        self.assertEqual(result['covered'],70);self.assertTrue(result['reads'][0]['wraps_origin'])
        self.assertEqual(sum(result['depth']),70)
    def test_whole_plasmid_insertion_and_native_evidence_roundtrip(self):
        from smart_tools.plasmid_verify import verify_plasmid
        from core.workspace_state import reference_hash,validate_workspace
        ref=dna(25000);rotated=ref[17000:]+ref[:17000];read=rotated[:300]+'A'+rotated[300:]
        result=verify_plasmid(ref,['consensus'],[read],min_identity=98)
        self.assertEqual(result['covered'],len(ref));self.assertEqual(len(result['reads'][0]['insertions']),1)
        self.assertEqual(validate_workspace(dict(reference_sha256=reference_hash(ref),read_alignment=result),ref)['read_alignment'],result)
    def test_low_quality_calls_do_not_increase_coverage(self):
        from smart_tools.coverage import review_reads
        ref=dna();read=ref[20:100];quality=[30]*80;quality[12]=2
        result=review_reads(ref,['read'],[read],read_qualities=[quality],min_quality=20)
        self.assertEqual(result['covered'],79);self.assertEqual(result['depth'][32],0)
    def test_contig_consensus_keeps_aligned_read_evidence(self):
        from smart_tools.contigs import assemble_reads
        ref=dna();result=assemble_reads([dict(name='left',sequence=ref[:120]),dict(name='right',sequence=ref[60:])],min_overlap=40)
        self.assertEqual(len(result['contigs']),1)
        contig=result['contigs'][0];self.assertEqual(contig['consensus'],ref)
        self.assertEqual([r.replace('-','') for r in contig['alignment']['rows']],[ref[:120],ref[60:]])


class PublishedScoringTests(unittest.TestCase):
    def test_crisprscan_matches_all_upstream_examples(self):
        from smart_tools.crispr import crisprscan
        contexts=['CCCCCCCCCCCTGCTGATGCTAGATAAGGTTGTGA','GGACCTATCGATGCTGATGCTAGATATGGTTGTGA','GGAAAAAAAAAAACTGATGCTAGATACGGTTGTGA','GGACCTATCGATGCTCGTGCTGGGTACGGTTGTGA','GCCCCCCTCGATGCTGATGCTAGATAGGGCACACA']
        self.assertEqual([round(crisprscan(s),3) for s in contexts],[.531,.531,.450,.712,.618])
        self.assertIsNone(crisprscan('N'*35))
    def test_mit_perfect_and_single_position_reference_formula(self):
        from smart_tools.crispr import mit_score
        self.assertEqual(mit_score('A'*20,'A'*20),1)
        self.assertAlmostEqual(mit_score('A'*20,'A'*19+'C'),1-.583)
        self.assertIsNone(mit_score('N'*20,'A'*20))


class PrimerLibraryTests(unittest.TestCase):
    def test_edit_preserves_identity_and_duplicate_conflict_rolls_back(self):
        import sqlite3
        from core.primer_database import PrimerDatabase
        with TemporaryDirectory() as folder:
            db=PrimerDatabase(Path(folder)/'library.sqlite')
            try:
                db.save_many([dict(name='one',sequence='ACGTCAGT'),dict(name='two',sequence='TCGACAGT')]);one=next(e for e in db.search() if e['name']=='one');key=one['id']
                db.update_entry(key,dict(one,name='updated',stock='box A'));updated=next(e for e in db.search() if e['id']==key);self.assertEqual(updated['stock'],'box A')
                with self.assertRaises(sqlite3.IntegrityError):db.update_entry(key,dict(name='two',sequence='TCGACAGT'))
                self.assertEqual(next(e for e in db.search() if e['id']==key)['name'],'updated')
            finally:db.close()
    def test_batch_is_atomic_and_search_escapes_wildcards(self):
        from core.primer_database import PrimerDatabase
        with TemporaryDirectory() as folder:
            db=PrimerDatabase(Path(folder)/'library.sqlite')
            try:
                db.save_many([dict(name='a_100%',sequence='ACGTCAGT',labels=['test'])])
                with self.assertRaises(ValueError):db.save_many([dict(name='good',sequence='ACGTCAGT'),dict(name='bad',sequence='BAD!')])
                self.assertEqual(len(db.search()),1);self.assertEqual(len(db.search('100%')),1);self.assertEqual(db.search('aX100'),[])
            finally:db.close()
    def test_circular_primer_binding_crosses_origin(self):
        from core.primer_database import annotated_primers
        ref=dna();oligo=ref[-6:]+ref[:6]
        hits=annotated_primers(Sequence(seq=ref,topology='circular'),[dict(name='junction',sequence=oligo)])
        self.assertEqual(len(hits),1);self.assertEqual((hits[0].start,hits[0].end),(174,186))


if __name__=='__main__':unittest.main()
