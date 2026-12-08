"""Draft pure reference tests to migrate with the feature-summary implementation."""
import copy,unittest
from core.sequence import Sequence
from core.features import Feature
from core.feature_summary import feature_summary


class StagedFeatureSummaryTests(unittest.TestCase):
    def summary(self,source,feature):
        before=copy.deepcopy(source.to_dict());annotation=copy.deepcopy(feature.to_dict())
        value=feature_summary(source,feature)
        self.assertEqual(source.to_dict(),before);self.assertEqual(feature.to_dict(),annotation)
        return value

    def test_reverse_joined_parts_keep_declared_coding_order(self):
        s=Sequence(seq='TTA'+'C'*9+'CAT')
        f=Feature(type='CDS',start=0,end=15,strand=-1,parts=[[12,15],[0,3]])
        result=self.summary(s,f)
        self.assertEqual(result['preview'],'ATGTAA');self.assertEqual(result['region_text'],'13–15, 1–3')
        self.assertEqual((result['length'],result['amino_symbols'],result['stop_codons']),(6,1,1))
        self.assertAlmostEqual(result['gc'],100/6)

    def test_codon_start_retains_feature_dna_but_offsets_translation(self):
        s=Sequence(seq='AATGTAA');f=Feature(type='CDS',start=0,end=7,qualifiers={'codon_start':['2']})
        result=self.summary(s,f);self.assertEqual(result['preview'],'AATGTAA')
        self.assertEqual((result['length'],result['amino_symbols'],result['stop_codons']),(7,1,1))

    def test_declared_repeated_parts_count_without_deduplicating(self):
        s=Sequence(seq='ATGAAATAA');f=Feature(type='CDS',start=0,end=9,parts=[[0,3],[3,6],[3,6],[6,9]],qualifiers={'ribosomal_slippage':''})
        result=self.summary(s,f);self.assertEqual(result['preview'],'ATGAAAAAATAA')
        self.assertEqual((result['length'],result['amino_symbols'],result['stop_codons']),(12,3,1))

    def test_explicit_review_marker_does_not_produce_a_count(self):
        s=Sequence(seq='ATGTAA');f=Feature(type='CDS',start=0,end=6,qualifiers={'gge_translation_review':'Review the original coding order'})
        result=self.summary(s,f);self.assertIsNone(result['amino_symbols']);self.assertIn('original coding order',result['translation_review'])

    def test_invalid_exception_is_visible_as_review_reason(self):
        s=Sequence(seq='ATGTAA');f=Feature(type='CDS',start=0,end=6,qualifiers={'transl_except':'(pos:2..4,aa:Sec)'})
        result=self.summary(s,f);self.assertIsNone(result['amino_symbols']);self.assertIn('complete coding-order codon',result['translation_review'])

    def test_unwrapped_forward_origin_and_split_origin_agree(self):
        s=Sequence(seq='TAA'+'C'*94+'ATG',topology='circular')
        unwrapped=Feature(type='CDS',start=97,end=103)
        split=unwrapped.copy(end=3,parts=[[97,100],[0,3]])
        a=self.summary(s,unwrapped);b=self.summary(s,split)
        self.assertEqual(a,b);self.assertEqual(a['preview'],'ATGTAA')

    def test_repeated_large_parts_are_bounded_before_translation(self):
        s=Sequence(seq='A'*300);f=Feature(type='CDS',start=0,end=300,parts=[[0,300]]*1000)
        result=self.summary(s,f);self.assertEqual(result['length'],300000)
        self.assertEqual(len(result['preview']),42);self.assertIsNone(result['gc']);self.assertIn('size limit',result['translation_review'])

    def test_large_or_malformed_locations_fail_explicitly(self):
        s=Sequence(seq='ACGT'*10)
        for parts in ([[0,10**200]],[[0,1]]*10001,[None]):
            with self.assertRaises(ValueError):feature_summary(s,Feature(type='gene',parts=parts))

if __name__=='__main__':unittest.main(verbosity=2)
