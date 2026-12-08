import copy,unittest
from core.features import Feature
from core.sequence import Sequence
from ui.feature_details import card_text


class StagedFeatureCardTests(unittest.TestCase):
    def test_user_metadata_is_literal_and_source_is_retained(self):
        feature=Feature(name='<b>Feature</b>',type='gene',start=0,end=6,notes='<img src="file:///example">\nSecond line',qualifiers={'<key>':'<value>'})
        source=Sequence(seq='ATGTAA');before=copy.deepcopy(feature.to_dict())
        title,body=card_text(source,feature)
        self.assertEqual(title,'<b>Feature</b>');self.assertIn('&lt;img',body);self.assertNotIn('<img',body)
        self.assertIn('&lt;key&gt;',body);self.assertIn('&lt;value&gt;',body);self.assertIn('<br>Second line',body)
        self.assertEqual(feature.to_dict(),before)

    def test_joined_summary_uses_true_length_and_translation(self):
        feature=Feature(type='CDS',start=0,end=15,parts=[[0,3],[12,15]])
        _,body=card_text(Sequence(seq='ATG'+'C'*9+'TAA'),feature)
        self.assertIn('1–3, 13–15 (6 bp)',body);self.assertIn('1 amino-acid symbol · 1 stop codon',body)
        self.assertIn('ATGTAA',body);self.assertNotIn('ATGCCCC',body)

    def test_invalid_location_and_review_marker_do_not_invent_translation(self):
        _,body=card_text(Sequence(seq='ATGTAA'),Feature(type='CDS',start=0,end=100))
        self.assertIn('Location unavailable',body);self.assertNotIn('amino-acid symbols',body)
        _,body=card_text(Sequence(seq='ATGTAA'),Feature(type='CDS',start=0,end=6,qualifiers={'gge_translation_review':'Check <order>'}))
        self.assertIn('Translation requires review',body);self.assertIn('Check &lt;order&gt;',body);self.assertNotIn('amino-acid symbols',body)

    def test_long_notes_are_bounded_without_changing_the_record(self):
        f=Feature(type='gene',start=0,end=6,notes='N'*10000)
        _,body=card_text(Sequence(seq='ATGTAA'),f)
        self.assertLess(len(body),1500);self.assertEqual(len(f.notes),10000);self.assertIn('…',body)

if __name__=='__main__':unittest.main()
