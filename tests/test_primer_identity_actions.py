"""Equal primer records must remain independent editing targets."""
import copy,unittest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer

class PrimerIdentityActionTests(unittest.TestCase):
    def core(self):
        first=Primer(name='Same primer',sequence='ACGT'*5,start=4,end=24)
        second=copy.deepcopy(first);core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*30,primers=[first,second]))
        return core,first,second
    def test_edit_second_identical_record_and_undo(self):
        c,a,b=self.core();before=c.sequence.to_dict();changed=copy.deepcopy(b);changed.name='Edited second';c.update_primer(b,changed)
        self.assertIs(c.sequence.primers[0],a);self.assertEqual([p.name for p in c.sequence.primers],['Same primer','Edited second'])
        c.undo();self.assertEqual(c.sequence.to_dict(),before)
    def test_delete_second_identical_record_and_undo(self):
        c,a,b=self.core();before=c.sequence.to_dict();c.remove_primer(b);self.assertEqual(len(c.sequence.primers),1);self.assertIs(c.sequence.primers[0],a)
        c.undo();self.assertEqual(c.sequence.to_dict(),before)
    def test_stale_equal_copy_cannot_edit_or_delete_current_record(self):
        c,a,b=self.core();stale=copy.deepcopy(b);c.remove_primer(stale);c.update_primer(stale,Primer(name='Wrong'))
        self.assertFalse(c.can_undo);self.assertEqual(len(c.sequence.primers),2)
    def test_visibility_is_one_undo_step_and_ignores_stale_equal_records(self):
        c,a,b=self.core();self.assertEqual(c.set_primer_visibility([copy.deepcopy(a)],False),0)
        self.assertEqual(c.set_primer_visibility([b],False),1);self.assertTrue(a.visible);self.assertFalse(b.visible)
        self.assertEqual(c.set_primer_visibility([b],False),0);c.undo();self.assertTrue(all(p.visible for p in c.sequence.primers));self.assertFalse(c.can_undo)

if __name__=='__main__':unittest.main()
