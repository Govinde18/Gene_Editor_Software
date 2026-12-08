"""Document reopening must retain distinct primer records and saved context."""
import copy,tempfile,unittest
from pathlib import Path
from core.engine import CoreEngine
from core.commands import InsertCommand
from tests.test_homology_annotations import donor

class PrimerDocumentRoundtripTests(unittest.TestCase):
    def test_genbank_reopening_preserves_duplicate_primer_record_multiplicity(self):
        source=donor();before=copy.deepcopy(source.to_dict())
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'duplicate.gb');writer=CoreEngine();writer.set_sequence(source.clone());writer.save(path)
            reader=CoreEngine();reader.load_file(path)
        self.assertEqual(len(reader.sequence.primers),4)
        duplicates=[p for p in reader.sequence.primers if p.name=='Duplicate donor oligo'];self.assertEqual(len(duplicates),2);self.assertIsNot(duplicates[0],duplicates[1])
        self.assertEqual(source.to_dict(),before)

    def test_native_sidecar_merge_preserves_linked_construct_history(self):
        writer=CoreEngine();writer.set_sequence(donor());writer.checkpoint_construct('Reviewed annotated donor');writer.do(InsertCommand(150,'A'));expected=copy.deepcopy(writer.experiment_history)
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'history.gge');writer.save(path);reader=CoreEngine();reader.load_file(path)
        self.assertEqual(reader.experiment_history,expected);self.assertEqual(len(reader.sequence.primers),4)

    def test_dna_unbound_placeholder_strand_does_not_invent_extra_records(self):
        from core.sequence import Sequence
        from core.primers import Primer
        for count in (1,2):
            with self.subTest(records=count),tempfile.TemporaryDirectory() as folder:
                primer=Primer(name='Unbound reverse',sequence='CGTCGTCGTCGT',strand=-1)
                source=Sequence(seq='A'*80,primers=[copy.deepcopy(primer) for _ in range(count)])
                path=str(Path(folder)/'unbound.dna');writer=CoreEngine();writer.set_sequence(source);writer.save(path);reader=CoreEngine();reader.load_file(path)
                self.assertEqual(len(reader.sequence.primers),count);self.assertTrue(all(not p.is_bound for p in reader.sequence.primers))

if __name__=='__main__':unittest.main()
