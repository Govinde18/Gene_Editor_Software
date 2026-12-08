"""Reviewed insertion preserves coordinates, rejects stale edits and undoes atomically."""
import unittest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.reviewed_edit import pasted_sequence,prepare_edit,ReviewedEditCommand


class ReviewedEditTests(unittest.TestCase):
    def test_strict_single_record_paste(self):
        self.assertEqual(pasted_sequence('>donor\nacgt nry\n').seq,'ACGTNRY')
        for text in ('ACG!T','>a\nACG\n>b\nTGC','LOCUS       protein 3 aa\n'):
            with self.assertRaises(ValueError):pasted_sequence(text)

    def test_replacement_and_undo_are_exact(self):
        source=Sequence(name='Recipient',seq='AAAACCCCGGGG',topology='linear',features=[Feature(name='retained',start=8,end=12)])
        source.dna_colors=[dict(start=8,end=12,color='#00ff00')]
        before=source.to_dict();plan=prepare_edit(source,4,8,Sequence(seq='TT',topology='linear'))
        self.assertEqual(source.to_dict(),before)
        command=ReviewedEditCommand(plan);command.apply(source)
        self.assertEqual(source.seq,'AAAATTGGGG');self.assertEqual((source.features[0].start,source.features[0].end),(6,10))
        self.assertEqual(command.cursor_after,6);after=source.to_dict()
        command.revert(source);self.assertEqual(source.to_dict(),before)
        command.apply(source);self.assertEqual(source.to_dict(),after)

    def test_annotation_transfer_offsets_and_reverse_complement(self):
        donor=Sequence(seq='AACCGGTT',topology='linear',features=[Feature(name='donor',start=0,end=4)],primers=[Primer(name='bound',sequence='AACC',start=0,end=4),Primer(name='unbound',sequence='TTTT')])
        donor.dna_colors=[dict(start=0,end=4,color='#ff0000')]
        source=Sequence(seq='AAAA',topology='linear')
        for reverse,coordinates,strand in ((False,(2,6),1),(True,(6,10),-1)):
            plan=prepare_edit(source,2,2,donor,reverse=reverse)
            feature=plan.result.features[0];primer=plan.result.primers[0]
            self.assertEqual((feature.start,feature.end),coordinates);self.assertEqual(feature.strand,strand)
            self.assertEqual((primer.start,primer.end),coordinates);self.assertEqual(len(plan.result.primers),1)
            self.assertEqual((plan.result.dna_colors[0]['start'],plan.result.dna_colors[0]['end']),coordinates)
            self.assertTrue(any('unbound' in notice for notice in plan.notices))
        plan=prepare_edit(source,2,2,donor,transfer=False)
        self.assertFalse(plan.result.features or plan.result.primers or plan.result.dna_colors)

    def test_stale_plan_rejects_without_mutating(self):
        source=Sequence(seq='ACGT',topology='linear');plan=prepare_edit(source,2,2,Sequence(seq='GG'))
        source.seq='TCGT';before=source.to_dict()
        with self.assertRaisesRegex(ValueError,'source changed'):ReviewedEditCommand(plan).apply(source)
        self.assertEqual(source.to_dict(),before)

    def test_delete_all_and_empty_document_insert(self):
        source=Sequence(seq='ACGT',topology='linear');plan=prepare_edit(source,0,4,Sequence(seq=''))
        self.assertEqual(plan.result.seq,'');self.assertEqual(ReviewedEditCommand(plan).kind,'delete')
        self.assertEqual(prepare_edit(plan.result,0,0,Sequence(seq='G')).result.seq,'G')
        for start,end in ((-1,0),(0,5),(3,2),(True,2)):
            with self.assertRaises(ValueError):prepare_edit(source,start,end,Sequence(seq='G'))
        with self.assertRaises(ValueError):prepare_edit(source,0,0,Sequence(seq=''))


if __name__=='__main__':unittest.main()
