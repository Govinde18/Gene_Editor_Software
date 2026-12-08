"""Batch preparation is isolated and commits all primers in one Undo step."""
import copy,unittest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer
from core.primer_batches import add_primers

class PrimerBatchTests(unittest.TestCase):
    def core(self):
        c=CoreEngine();c.set_sequence(Sequence(seq='ACGT'*50,topology='circular'));return c
    def test_batch_is_one_undo_step_and_does_not_modify_inputs(self):
        c=self.core();p=[Primer(name='Forward',sequence='ACGT'*5),Primer(name='Second',sequence='GTAC'*5)]
        original=copy.deepcopy(p);events=[];c.subscribe('primers_changed',lambda *_:events.append(1))
        self.assertEqual(add_primers(c,p),2);self.assertEqual(p,original);self.assertEqual(len(c.sequence.primers),2)
        self.assertEqual(len(events),1);self.assertTrue(all(x.is_bound for x in c.sequence.primers))
        c.undo();self.assertEqual(c.sequence.primers,[]);self.assertFalse(c.can_undo)
        c.redo();self.assertEqual(len(c.sequence.primers),2)
    def test_invalid_later_record_cannot_partially_add_batch(self):
        c=self.core();before=copy.deepcopy(c.sequence.to_dict());p=[Primer(sequence='ACGT'*5),Primer(sequence='INVALID')]
        with self.assertRaises(ValueError):add_primers(c,p)
        self.assertEqual(c.sequence.to_dict(),before);self.assertFalse(c.can_undo);self.assertEqual(p[0].start,-1)
    def test_empty_and_missing_document_do_not_create_edits(self):
        c=self.core();self.assertEqual(add_primers(c,[]),0);self.assertFalse(c.can_undo)
        self.assertEqual(add_primers(CoreEngine(),[Primer(sequence='ACGT'*5)]),0)
    def test_later_input_edits_do_not_change_committed_primers(self):
        c=self.core();p=Primer(name='Original',sequence='ACGT'*5);add_primers(c,[p],locate=False)
        p.name='Changed';p.sequence='TTTTTTTT';self.assertEqual(c.sequence.primers[0].name,'Original');self.assertFalse(c.sequence.primers[0].is_bound)
        c.undo();c.redo();self.assertEqual(c.sequence.primers[0].sequence,'ACGT'*5)

if __name__=='__main__':unittest.main()
