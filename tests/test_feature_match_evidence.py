"""Current search evidence replaces inherited scores and preserves safe provenance."""
import os,copy,random,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.feature_library import FeatureLibrary
from core.sequence import Sequence
from core.primers import reverse_complement
from core.engine import CoreEngine
rng=random.Random(31031)
DNA=''.join(rng.choice('ACGT') for _ in range(60))

class FeatureMatchEvidenceTests(unittest.TestCase):
    def library(self,qualifiers=None,notes='Library annotation notes'):
        return FeatureLibrary([dict(name='Generated template',type='CDS',sequence=DNA,notes=notes,qualifiers=qualifiers or {})])
    def test_exact_match_replaces_stale_scores_and_coordinates_without_changing_template(self):
        q={'gge_match_identity':'.81','gge_match_coverage':'.5','gge_match_method':'old_method','gge_match_target_start':'42','citation':'Generated citation','note':['Library note'],'inference':'Old source inference'}
        lib=self.library(q,notes='Old search described 81% identity');before=copy.deepcopy(lib.templates)
        f=lib.detect(Sequence(seq='AAA'+DNA+'TTT',topology='linear'))[0]
        self.assertEqual((f.start,f.end,f.strand),(3,63,1));self.assertEqual(f.qualifiers['gge_match_identity'],'1.000000');self.assertEqual(f.qualifiers['gge_match_coverage'],'1.000000')
        self.assertIn('exact match to',f.qualifiers['inference']);self.assertEqual(f.qualifiers['gge_template_inference'],'Old source inference')
        self.assertEqual(f.qualifiers['gge_match_method'],'exact_dna');self.assertNotIn('gge_match_target_start',f.qualifiers)
        self.assertEqual(f.qualifiers['gge_match_template_length'],'60');self.assertEqual(lib.templates,before)
        self.assertTrue(f.notes.startswith('Current match: exact DNA'));self.assertIn('Template notes (from library):',f.notes)
        f.qualifiers['note'].append('Output-only change');self.assertEqual(lib.templates[0]['qualifiers']['note'],['Library note'])
    def test_one_substitution_partial_match_retains_citation_but_not_coding_instructions(self):
        q={'citation':'Generated citation','source_accession':'Fixture.1','source_region_1based':'10..69','inference':'Generated source inference','translation':['OLDPROTEIN'],'transl_except':['(pos:4..6,aa:Sec)'],'codon_start':['2'],'ribosomal_slippage':[''],'gge_match_identity':'1','gge_match_coverage':'1'}
        lib=self.library(q);before=copy.deepcopy(lib.templates);mut=DNA[:25]+('A' if DNA[25]!='A' else 'C')+DNA[26:]
        hits=lib.detect(Sequence(seq='CCC'+mut+'TTT',topology='linear'),similarity=True,min_identity=.95,min_coverage=.9)
        self.assertEqual(len(hits),1);f=hits[0];self.assertEqual(f.type,'misc_feature');self.assertEqual((f.start,f.end),(3,63))
        self.assertEqual(f.qualifiers['gge_match_identity'],f'{59/60:.6f}');self.assertEqual(f.qualifiers['gge_match_coverage'],'1.000000')
        self.assertEqual(f.qualifiers['citation'],'Generated citation');self.assertEqual(f.qualifiers['gge_template_inference'],'Generated source inference')
        for key in ('translation','transl_except','codon_start','ribosomal_slippage'):self.assertNotIn(key,f.qualifiers)
        self.assertIn('Library annotation notes',f.notes);self.assertEqual(lib.templates,before)
    def test_reverse_partial_match_reports_actual_template_coverage(self):
        f=self.library({'gge_match_identity':'.2','gge_match_coverage':'1'}).detect(Sequence(seq='CCC'+reverse_complement(DNA[6:-6])+'TTT',topology='linear'),similarity=True,min_identity=.95,min_coverage=.8)[0]
        self.assertEqual((f.start,f.end,f.strand),(3,51,-1));self.assertEqual(f.qualifiers['gge_match_identity'],'1.000000');self.assertEqual(f.qualifiers['gge_match_coverage'],'0.800000');self.assertEqual(f.type,'misc_feature')
    def test_exact_coding_exception_still_requires_coordinate_review(self):
        f=self.library({'transl_except':['(pos:4..6,aa:Sec)']}).detect(Sequence(seq='CCC'+DNA+'TTT',topology='linear'))[0]
        self.assertIn('transl_except',f.qualifiers);self.assertIn('must be reviewed',f.qualifiers['gge_translation_review'])
    def test_partial_features_do_not_gain_a_protein_track_from_template_translation(self):
        from smart_tools.sequence_tracks import feature_translation_cells
        text=DNA[5:-5];lib=self.library({'translation':['OLDPROTEIN']})
        s=Sequence(seq=text,topology='linear');s.features=lib.detect(s,similarity=True,min_identity=.95,min_coverage=.8)
        self.assertTrue(s.features);self.assertEqual(feature_translation_cells(s),[])

class MatchEvidenceUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dialog(self,text,qualifiers,similarity=False):
        from ui.feature_library_dialog import FeatureLibraryDialog
        c=CoreEngine();c.set_sequence(Sequence(seq=text,topology='linear'))
        lib=FeatureLibrary([dict(name='Generated evidence template',type='CDS',sequence=DNA,qualifiers=qualifiers,notes='Generated source notes')]);d=FeatureLibraryDialog(c,lib)
        self.addCleanup(d.deleteLater);self.addCleanup(d.reject);d.similarity.setChecked(similarity)
        with patch.object(d.job,'start'):d.detect()
        d.completed({'features':[f.to_dict() for f in lib.detect(c.sequence,similarity=similarity)]});return d,c
    def test_exact_hit_with_non_numeric_legacy_scores_is_reviewable_and_checked(self):
        from PySide6.QtCore import Qt
        d,c=self.dialog('AAA'+DNA+'TTT',{'gge_match_identity':'not a number','gge_match_coverage':'.1'})
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Checked);self.assertIn('Exact proposal',d.proposal_label.text());self.assertIn('Match method: Exact DNA search',d.proposal_details.toPlainText())
        self.assertEqual(c.sequence.features,[])
    def test_partial_hit_stays_unchecked_and_shows_citation_and_template_context(self):
        from PySide6.QtCore import Qt
        mut=DNA[:25]+('A' if DNA[25]!='A' else 'C')+DNA[26:]
        d,c=self.dialog('CCC'+mut+'TTT',{'citation':'Generated citation','gge_match_identity':'1','gge_match_coverage':'1'},True)
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked);self.assertFalse(d.apply_button.isEnabled())
        self.assertIn('Putative partial/similar',d.proposal_label.text());self.assertIn('Citation: Generated citation',d.proposal_details.toPlainText());self.assertIn('Template length (bp): 60',d.proposal_details.toPlainText())
        self.assertEqual(c.sequence.features,[])

if __name__=='__main__':unittest.main()
