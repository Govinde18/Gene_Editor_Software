import copy,random,unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from core.alignment_io import validate_alignment,read_alignment,write_alignment,prepare_alignment_export
from core.alignment_document import AlignmentDocument
from alignment_evidence_fixtures import evidence,STOCKHOLM


class EvidenceEditingTests(unittest.TestCase):
    def test_legacy_misaligned_evidence_can_be_preserved_without_guessing(self):
        import json
        from core.alignment_io import recover_alignment_metadata
        data=evidence();data['rows']=['ACGT','ATGT'];original=json.dumps(data)
        with TemporaryDirectory() as folder:
            source=Path(folder)/'old.ggealign';source.write_text(original)
            with self.assertRaises(ValueError):read_alignment(source)
            recovered=recover_alignment_metadata(source);self.assertEqual(recovered['rows'],data['rows']);self.assertNotIn('read_qualities',recovered)
            raw=json.loads(recovered['quarantined_metadata']['data']);self.assertEqual(raw['read_qualities'],data['read_qualities']);self.assertEqual(source.read_text(),original)
            destination=Path(folder)/'recovered.ggealign';write_alignment(recovered,destination);self.assertEqual(read_alignment(destination),recovered)
    def test_recovery_rejects_invalid_sequences_and_valid_files(self):
        import json
        from core.alignment_io import recover_alignment_metadata
        with TemporaryDirectory() as folder:
            source=Path(folder)/'input.ggealign';write_alignment(evidence(),source)
            with self.assertRaisesRegex(ValueError,'normally'):recover_alignment_metadata(source)
            bad=evidence();bad['rows'][0]='INVALID!';source.write_text(json.dumps(bad))
            with self.assertRaises(ValueError):recover_alignment_metadata(source)
    def test_trim_preserves_phred_source_positions_and_exact_undo(self):
        original=evidence();document=AlignmentDocument(original);document.keep_columns(1,5);result=document.record
        self.assertEqual(result['rows'],['C--G','T--G']);self.assertEqual(result['read_qualities'][0],[5,None,None,None])
        self.assertEqual(result['source_coordinates']['positions'],[[2,None,None,3],[6,None,None,5]])
        self.assertEqual(result['source_coordinates']['lengths'],[8,10]);document.undo();self.assertEqual(document.record,original);document.redo();validate_alignment(document.record)
    def test_remove_gap_columns_moves_every_evidence_track(self):
        document=AlignmentDocument(evidence());document.remove_gap_columns();result=document.record
        self.assertEqual(result['rows'],['ACGT','ATGT']);self.assertEqual(result['read_qualities'][0],[30,5,None,40]);self.assertEqual(result['source_coordinates']['positions'][1],[7,6,5,4])
    def test_invalid_quality_gap_coordinate_and_orientation_tracks_reject(self):
        mutations=[lambda d:d['read_qualities'][0].pop(),lambda d:d['read_qualities'][0].__setitem__(2,20),lambda d:d['read_qualities'][0].__setitem__(0,True),lambda d:d['source_coordinates']['positions'][0].__setitem__(0,99),lambda d:d['source_coordinates']['positions'][1].__setitem__(1,8),lambda d:d['read_strands'].__setitem__(0,0)]
        for mutate in mutations:
            data=evidence();mutate(data)
            with self.subTest(data=data),self.assertRaises(ValueError):validate_alignment(data)
    def test_plain_alignment_gets_honest_input_coordinates_on_first_edit(self):
        document=AlignmentDocument(dict(format='gge-alignment',version=1,molecule='protein',names=['p'],rows=['MK--LV']))
        document.keep_columns(1,6);self.assertEqual(document.record['source_coordinates']['positions'],[[1,None,None,2,3]])
        self.assertIn('before column editing',document.record['source_coordinates']['labels'][0]);self.assertEqual(document.record['source_coordinates']['lengths'],[4])
    def test_native_and_recovery_preserve_trimmed_evidence(self):
        from core.recovery import decode_recovery
        document=AlignmentDocument(evidence());document.remove_gap_columns()
        with TemporaryDirectory() as folder:
            path=Path(folder)/'reads.ggealign';write_alignment(document.record,path);self.assertEqual(read_alignment(path),document.record)
        restored=decode_recovery(dict(format='govinde-recovery',version=1,kind='alignment',payload=document.record));self.assertEqual(restored,document.record)
    def test_lossy_export_requires_review_before_replacing_destination(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/'evidence.afa';path.write_text('original')
            with self.assertRaisesRegex(ValueError,'Phred'):write_alignment(evidence(),path)
            self.assertEqual(path.read_text(),'original');text,losses=prepare_alignment_export(evidence(),path);self.assertIn('>forward',text);self.assertTrue(losses)
            write_alignment(evidence(),path,allow_loss=True);self.assertEqual(read_alignment(path)['rows'],evidence()['rows'])


class StockholmPreservationTests(unittest.TestCase):
    def read(self,folder):
        path=Path(folder)/'input.sto';path.write_text(STOCKHOLM);return read_alignment(path)
    def test_repeated_global_custom_sequence_and_column_tags_survive(self):
        with TemporaryDirectory() as folder:
            data=self.read(folder);annotation=data['stockholm']
            self.assertEqual(annotation['gr'][0]['PP'],'99..87');self.assertEqual(annotation['gc']['SS_cons'],'<<..>>');self.assertIn(['ZZ','preserved custom tag'],annotation['gs'][0])
            path=Path(folder)/'native.ggealign';write_alignment(data,path);self.assertEqual(read_alignment(path),data)
            path=Path(folder)/'output.sto';write_alignment(data,path);again=read_alignment(path)
            self.assertEqual(again['stockholm'],data['stockholm']);self.assertEqual(again['rows'],data['rows'])
            optional=Path(folder)/'no-counter.sto';optional.write_text(STOCKHOLM.replace('#=GF SQ 2\n',''));without=read_alignment(optional);write_alignment(without,path);self.assertEqual(read_alignment(path)['stockholm'],without['stockholm'])
    def test_column_edit_keeps_markup_in_register_and_marks_review(self):
        with TemporaryDirectory() as folder:
            data=self.read(folder);document=AlignmentDocument(data);original=copy.deepcopy(document.record);document.remove_gap_columns();self.assertEqual(document.record['stockholm']['gr'][0]['PP'],'9987');self.assertEqual(document.record['stockholm']['gc']['SS_cons'],'<<>>');self.assertTrue(document.record['annotation_review'])
            with self.assertRaisesRegex(ValueError,'review'):write_alignment(document.record,Path(folder)/'edited.sto')
            document.undo();self.assertEqual(document.record,original)
    def test_row_rename_retains_indexed_annotations_and_flags_embedded_trees(self):
        with TemporaryDirectory() as folder:
            document=AlignmentDocument(self.read(folder));document.rename_row(0,'renamed');path=Path(folder)/'renamed.sto';write_alignment(document.record,path,allow_loss=True);result=read_alignment(path)
            self.assertEqual(result['names'][0],'renamed');self.assertIn(['AC','SYNTH001'],result['stockholm']['gs'][0]);self.assertTrue(document.record['annotation_review'])
    def test_misaligned_markup_and_unknown_sequence_tags_reject(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/'bad.sto'
            for text in (STOCKHOLM.replace('99.','9.'),STOCKHOLM.replace('#=GS one ZZ','#=GS absent ZZ')):
                path.write_text(text)
                with self.assertRaises((ValueError,AssertionError)):read_alignment(path)
    def test_aligned_fasta_descriptions_survive_native_and_fasta_export(self):
        with TemporaryDirectory() as folder:
            path=Path(folder)/'reads.afa';path.write_text('>one first synthetic row\nAC-G\n>two second synthetic row\nAT-G\n');data=read_alignment(path);self.assertEqual(data['row_descriptions'][0],'one first synthetic row')
            document=AlignmentDocument(data);document.rename_row(0,'changed');target=Path(folder)/'again.afa';write_alignment(document.record,target);self.assertIn('>changed first synthetic row',target.read_text())


class ContigSourceCoordinatesTests(unittest.TestCase):
    def test_trimmed_reverse_read_positions_refer_to_original_input_calls(self):
        from smart_tools.contigs import assemble_reads
        from core.sequence import COMPLEMENT
        rng=random.Random(822);reference=''.join(rng.choice('ACGT') for _ in range(180));reverse=reference[60:].translate(COMPLEMENT)[::-1]
        result=assemble_reads([dict(name='forward',sequence=reference[:120],qualities=[30]*120),dict(name='reverse',sequence='AAA'+reverse+'TT',qualities=[1]*3+[30]*120+[1]*2)],min_overlap=40)
        self.assertEqual(len(result['contigs']),1);alignment=result['contigs'][0]['alignment'];validate_alignment(alignment);index=alignment['names'].index('reverse');self.assertEqual(alignment['read_strands'][index],-1)
        positions=[p for p in alignment['source_coordinates']['positions'][index] if p is not None];self.assertEqual(positions,list(range(122,2,-1)));self.assertEqual(alignment['source_coordinates']['lengths'][index],125)
        for base,position in zip(alignment['rows'][index],alignment['source_coordinates']['positions'][index]):
            if position is not None:self.assertEqual(base,('AAA'+reverse+'TT')[position].translate(COMPLEMENT))


if __name__=='__main__':unittest.main()
