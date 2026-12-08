"""Strict prepared-template alternate sites never change the stored primer design."""
import copy,unittest
from types import SimpleNamespace
from core.designed_binding_review import review_designed_binding
from core.primers import reverse_complement

P='ACGTTGCAAGTCCTGA'
def primer(anneal=P,tail='GGATCC'):
    return SimpleNamespace(name='Generated designed primer',sequence=tail+anneal,overlap_region=tail,annealing_region=anneal,tm_annealing=60.0,tm_full=70.0)

class DesignedBindingReviewTests(unittest.TestCase):
    def test_forward_repeated_sites_require_the_complete_designed_annealing_suffix(self):
        p=primer();before=copy.deepcopy(vars(p));template=P+'CCCCCCCC'+P;r=review_designed_binding(p,'Prepared insert',template,1)
        self.assertEqual(r.binding.matching_sites,2);self.assertEqual(r.binding.sites[r.binding.selected_index].coordinates,(0,16,1));self.assertEqual(r.minimum_match,16);self.assertEqual(r.planned_tail,'GGATCC');self.assertEqual(vars(p),before)
        self.assertTrue(all(site.annealed.endswith(P) for site in r.binding.sites));self.assertIn('Prepared linear template only',r.scope)
    def test_reverse_review_opens_at_the_intended_template_end(self):
        p=primer(reverse_complement(P));template=P+'CCCCCCCC'+P;r=review_designed_binding(p,'Prepared backbone',template,-1);site=r.binding.sites[r.binding.selected_index]
        self.assertEqual(site.coordinates,(len(template)-16,len(template),-1));self.assertEqual(site.oriented,reverse_complement(P));self.assertEqual(r.binding.oligo,p.sequence);self.assertEqual(r.binding.matching_sites,2)
    def test_internal_mismatches_and_five_prime_only_matches_do_not_qualify(self):
        p=primer();mut=P[:8]+('A' if P[8]!='A' else 'C')+P[9:];template=P+'TTTT'+mut+'TTTT'+p.sequence[:16]+'AAAA';r=review_designed_binding(p,'Prepared',template,1)
        self.assertEqual(r.binding.matching_sites,1);self.assertTrue(all(site.kind=='3prime' and not site.mismatch_positions for site in r.binding.sites))
    def test_matching_tail_bases_at_an_alternate_site_do_not_reclassify_the_design(self):
        p=primer();template=P+'TTTT'+p.sequence+'TTTT';r=review_designed_binding(p,'Prepared',template,1)
        alternate=next(site for site in r.binding.sites if site.start!=0);self.assertEqual(alternate.annealed,p.sequence);self.assertEqual(alternate.prefix,'');self.assertEqual(r.planned_tail,'GGATCC');self.assertEqual(r.planned_annealing,P);self.assertEqual(p.overlap_region,'GGATCC')
    def test_prepared_linear_scope_does_not_invent_an_origin_spanning_site(self):
        anneal='ACGTCAGGACGTCAGG';p=primer(anneal,tail='');template=anneal+'TTTTTTTT'+anneal[:8];r=review_designed_binding(p,'Opened vector',template,1)
        self.assertEqual(r.binding.matching_sites,1);self.assertTrue(all(site.end<=len(template) for site in r.binding.sites))
        from core.hybridization import binding_sites
        self.assertTrue(any(hit[1]>len(template) for hit in binding_sites(template,p.sequence,True,len(anneal),None)))
    def test_review_snapshot_survives_later_primer_object_edits(self):
        p=primer();r=review_designed_binding(p,'Prepared',P+'CCCCCCCC'+P,1);p.name='Changed';p.sequence='A'*22;p.overlap_region='AAAAAA';self.assertEqual(r.binding.oligo,'GGATCC'+P);self.assertEqual(r.binding.name,'Generated designed primer');self.assertEqual(r.planned_tail,'GGATCC')
    def test_missing_mismatched_and_overlong_annealing_contexts_are_explicit(self):
        for template,strand in [('',1),('C'*80,1),(P+'CCC',0)]:
            with self.assertRaises(ValueError):review_designed_binding(primer(),'Bad context',template,strand)
        anneal='ACGT'*25+'A'
        with self.assertRaisesRegex(ValueError,'1–100'):review_designed_binding(primer(anneal),'Long context',anneal+'C'*20,1)
    def test_excessive_site_search_retains_recorded_evidence_with_a_limit_reason(self):
        r=review_designed_binding(primer('A'*16),'Repetitive prepared template','A'*6000,1)
        self.assertEqual(r.binding.matching_sites,0);self.assertTrue(r.binding.sites);self.assertFalse(r.binding.sites[0].calculated);self.assertIn('unavailable',r.binding.status.lower());self.assertIn('sites',r.binding.status.lower())

class DesignedBindingDialogTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import os
        os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def dispose(self,d):
        from PySide6.QtCore import QCoreApplication,QEvent
        d.close();d.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_lazy_review_uses_captured_design_and_does_not_change_planned_binding(self):
        from unittest.mock import patch
        from ui.cloning_primer_dialog import CloningPrimerDialog
        from ui.annotation_inspector import AnnotationInspector
        p=primer();d=CloningPrimerDialog(p,'Prepared',P+'CCCCCCCC'+P,1);self.addCleanup(self.dispose,d);self.assertIsNone(d._binding_site_review);selection=d.binding.map._selection;p.sequence='A'*22;p.name='Changed';seen=[]
        with patch.object(AnnotationInspector,'exec',new=lambda inspector:seen.append((inspector.oligo_text,inspector.binding_index,inspector.notice.text())) or 0):d.review_binding_sites()
        self.assertEqual(seen[0][0],'GGATCC'+P);self.assertIn('all 16 planned annealing bases',seen[0][2]);self.assertEqual(d.binding.map._selection,selection);self.assertEqual(d.evidence['tail'],'GGATCC');self.assertIsNotNone(d._binding_site_review)
    def test_reverse_planned_end_is_initial_with_previous_next_available(self):
        from unittest.mock import patch
        from ui.cloning_primer_dialog import CloningPrimerDialog
        from ui.annotation_inspector import AnnotationInspector
        p=primer(reverse_complement(P));template=P+'CCCCCCCC'+P;d=CloningPrimerDialog(p,'Prepared',template,-1);self.addCleanup(self.dispose,d);seen=[]
        def inspect(inspector):
            self.assertTrue(inspector.site_previous.isEnabled());self.assertFalse(inspector.site_next.isEnabled());self.assertEqual(inspector.binding_review.sites[inspector.binding_index].coordinates,(len(template)-16,len(template),-1));seen.append(True);return 0
        with patch.object(AnnotationInspector,'exec',new=inspect):d.review_binding_sites()
        self.assertEqual(seen,[True]);self.assertIn('2 calculated sites',d.site_review_status.text())
    def test_missing_and_overlong_template_contexts_have_no_actionable_search(self):
        from ui.cloning_primer_dialog import CloningPrimerDialog
        d=CloningPrimerDialog(primer());self.addCleanup(self.dispose,d);self.assertIsNone(d.site_review_button)
        anneal='ACGT'*25+'A';other=CloningPrimerDialog(primer(anneal),'Prepared',anneal+'CCCC',1);self.addCleanup(self.dispose,other);self.assertFalse(other.site_review_button.isEnabled());self.assertIn('planned binding view remains',other.site_review_status.text())
    def test_limited_search_is_not_reported_as_a_unique_primer(self):
        from unittest.mock import patch
        from ui.cloning_primer_dialog import CloningPrimerDialog
        from ui.annotation_inspector import AnnotationInspector
        d=CloningPrimerDialog(primer('A'*16),'Repetitive','A'*6000,1);self.addCleanup(self.dispose,d)
        with patch.object(AnnotationInspector,'exec',return_value=0):d.review_binding_sites()
        self.assertIn('unavailable',d.site_review_status.text().lower());self.assertFalse(d._binding_site_review.binding.sites[0].calculated)

if __name__=='__main__':unittest.main()
