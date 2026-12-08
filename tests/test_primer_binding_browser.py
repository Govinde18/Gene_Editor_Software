"""Primer-site browsing preserves source identity, explicit criteria and copy evidence."""
import os,copy,unittest
from dataclasses import FrozenInstanceError
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QPushButton
from PySide6.QtCore import QCoreApplication,QEvent,Qt
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from core.primer_binding_review import binding_review,site_text
from ui.annotation_inspector import AnnotationInspector

P='ACGTTGCAAGTCCTGA'

def source():
    p=Primer(name='Repeated <primer>',sequence=P,start=4,end=20)
    return Sequence(name='Generated binding review',seq='TTTT'+P+'CCCCC'+reverse_complement(P)+'GGGGG'+P+'TTTT',topology='linear',primers=[p],hybridization={'enabled':True,'min_match':16,'min_tm':0.0}),p

class PrimerBindingBrowserTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def dispose(self,w):w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def dialog(self,s,p,site=None):
        d=AnnotationInspector.for_primer(s,p,site);d.show();self.app.processEvents();self.addCleanup(self.dispose,d);return d
    def test_current_criteria_find_three_sites_on_both_strands_without_source_changes(self):
        s,p=source();before=copy.deepcopy(s.to_dict());r=binding_review(s,p)
        self.assertEqual(r.matching_sites,3);self.assertEqual([x.coordinates for x in r.sites],[(4,20,1),(25,41,-1),(46,62,1)])
        self.assertEqual(r.selected_index,0);self.assertTrue(all(x.oriented==P and x.annealed==P for x in r.sites));self.assertEqual(s.to_dict(),before)
        lines=site_text(r,0).splitlines();i=next(i for i,line in enumerate(lines) if line.startswith('Annealed oligo'))
        self.assertEqual(lines[i].index(P),lines[i+1].index('|'));self.assertEqual(lines[i].index(P),lines[i+2].index(P))
    def test_clicked_secondary_site_is_initial_and_preserves_saved_primary(self):
        s,p=source();r=binding_review(s,p,(25,41,-1));self.assertEqual(r.selected_index,1);self.assertEqual(r.primary,(4,20,1))
        self.assertIn('26–41 (reverse)',site_text(r,1));self.assertIn('Saved primary site: 5–20',site_text(r,1))
    def test_browsing_updates_reference_and_copy_without_relocating_the_primer(self):
        s,p=source();before=copy.deepcopy(s.to_dict());d=self.dialog(s,p)
        self.assertFalse(d.site_previous.isEnabled());self.assertTrue(d.site_next.isEnabled());QTest.mouseClick(d.site_next,Qt.LeftButton)
        self.assertEqual(d.binding_index,1);self.assertEqual(d.reference_text,reverse_complement(P));self.assertIn('2 of 3',d.site_count.text())
        button=next(b for b in d.findChildren(QPushButton) if b.text()=='Copy Reference DNA');QTest.mouseClick(button,Qt.LeftButton);self.assertEqual(self.app.clipboard().text(),reverse_complement(P))
        QTest.mouseClick(d.site_next,Qt.LeftButton);self.assertFalse(d.site_next.isEnabled());QTest.mouseClick(d.site_previous,Qt.LeftButton);self.assertEqual(d.binding_index,1)
        self.assertEqual(s.to_dict(),before)
    def test_snapshot_is_independent_even_if_source_and_criteria_change(self):
        s,p=source();d=self.dialog(s,p);saved=d.binding_review;s.seq='C'*len(s);p.sequence='A'*16;p.name='Changed';s.hybridization['enabled']=False
        d.show_binding_site(1);self.assertEqual(d.oligo_text,P);self.assertEqual(d.reference_text,reverse_complement(P));self.assertIn('Repeated <primer>',d.details.toPlainText())
        self.assertEqual(d.binding_review,saved)
        with self.assertRaises(FrozenInstanceError):saved.name='New name'
    def test_hybridization_off_does_not_trigger_a_prediction(self):
        s,p=source();s.hybridization['enabled']=False
        with patch('core.hybridization.binding_sites',side_effect=AssertionError('unexpected search')):r=binding_review(s,p)
        self.assertEqual(len(r.sites),1);self.assertEqual(r.matching_sites,0);self.assertFalse(r.sites[0].calculated);self.assertIn('display is off',r.status)
        d=self.dialog(s,p);self.assertFalse(d.site_previous.isEnabled());self.assertFalse(d.site_next.isEnabled())
    def test_unbound_no_sites_has_no_reference_or_enabled_navigation(self):
        p=Primer(sequence=P);s=Sequence(seq='C'*80,primers=[p],topology='linear',hybridization={'enabled':True,'min_match':16,'min_tm':0.0})
        d=self.dialog(s,p);self.assertEqual(d.binding_index,-1);self.assertEqual(d.reference_text,'');self.assertFalse(d.site_next.isEnabled());self.assertFalse(d.site_previous.isEnabled());self.assertIn('No recorded binding site',d.details.toPlainText())
    def test_recorded_site_outside_criteria_remains_explicitly_unvalidated(self):
        s,p=source();r=binding_review(s,p,(0,8,1));self.assertEqual(r.matching_sites,3);self.assertEqual(len(r.sites),4);self.assertFalse(r.sites[0].calculated)
        self.assertEqual(r.sites[0].annealed,'');self.assertIn('not a calculated match',r.status);self.assertIn('coordinates only',site_text(r,0))
    def test_origin_site_reference_and_oriented_evidence_are_complete(self):
        for reverse in (False,True):
            dna=P[8:]+'CCCCCCCC'+P[:8]
            if reverse:dna=reverse_complement(dna)
            p=Primer(sequence=P);s=Sequence(seq=dna,topology='circular',primers=[p],hybridization={'enabled':True,'min_match':16,'min_tm':0.0});r=binding_review(s,p)
            site=next(x for x in r.sites if x.end>len(s));self.assertEqual(site.oriented,P);self.assertEqual(site.strand,-1 if reverse else 1);self.assertIn('across origin',site_text(r,r.sites.index(site)))
    def test_five_prime_prefix_is_not_assumed_to_be_a_cloning_tail(self):
        s,p=source();p.sequence='TTGG'+P;s.hybridization['min_match']=16;r=binding_review(s,p)
        site=r.sites[r.selected_index];self.assertEqual(site.annealed,P);self.assertEqual(site.prefix,'TTGG');self.assertEqual(site.suffix,'');self.assertIn('not assumed to be a designed cloning tail',site_text(r,r.selected_index))
    def test_five_prime_only_match_warns_about_unmatched_three_prime_end(self):
        p=Primer(sequence=P+'GGGGTT');s=Sequence(seq='CCCC'+P+'AAAACCCC',topology='linear',primers=[p],hybridization={'enabled':True,'min_match':16,'min_tm':0.0,'show_5prime':True,'min_5prime':16});r=binding_review(s,p)
        self.assertEqual(r.matching_sites,1);site=r.sites[0];self.assertEqual(site.kind,'5prime');self.assertEqual(site.suffix,'GGGGTT');self.assertEqual(site.prefix,'');self.assertIn('does not establish primer extension',site_text(r,0))
    def test_internal_mismatch_uses_ordered_oligo_positions_and_reports_unavailable_tm(self):
        p=Primer(sequence='TTGG'+P[:8]+'C'+P[9:]);s=Sequence(seq='CCCC'+P+'AAAA',primers=[p],topology='linear',hybridization={'enabled':True,'min_match':12,'min_tm':0.0,'allow_mismatch':True});r=binding_review(s,p)
        site=next(x for x in r.sites if x.coordinates==(4,20,1));self.assertEqual(site.mismatch_positions,(13,));self.assertEqual(site.prefix,'TTGG');self.assertIn('13',site_text(r,r.sites.index(site)))
        with patch('core.hybridization.binding_sites',return_value=((4,20,1,16,None,'3prime',1),)):
            r=binding_review(s,p);self.assertIn('Tm: unavailable; no value invented',site_text(r,0))
    def test_candidate_limit_and_ambiguous_primers_keep_recorded_evidence(self):
        s,p=source()
        with patch('core.hybridization.binding_sites',side_effect=ValueError('Too many candidate primer sites')):r=binding_review(s,p)
        self.assertEqual(len(r.sites),1);self.assertFalse(r.sites[0].calculated);self.assertIn('Too many candidate',r.status)
        p.sequence='N'+P[1:];r=binding_review(s,p);self.assertIn('ambiguous',r.status);self.assertEqual(r.matching_sites,0)
    def test_removed_primer_and_invalid_requested_region_are_rejected(self):
        s,p=source()
        with self.assertRaises(ValueError):binding_review(s,Primer.from_dict(p.to_dict()))
        with self.assertRaises(ValueError):binding_review(s,p,(70,90,1))
        with self.assertRaises(ValueError):binding_review(s,p,(4,20,2))
    def test_duplicate_name_does_not_substitute_another_primer(self):
        s,p=source();other=Primer(name=p.name,sequence='T'*16,start=0,end=16);s.primers.insert(0,other);d=self.dialog(s,p,(25,41,-1));self.assertEqual(d.oligo_text,P);self.assertEqual(d.binding_index,1)
    def test_edit_dialog_reviews_saved_snapshot_and_disables_review_after_oligo_edits(self):
        from ui.primer_panel import PrimerEditDialog
        s,p=source();before=copy.deepcopy(s.to_dict());d=PrimerEditDialog(p,sequence=s,site=(25,41,-1));self.addCleanup(self.dispose,d);seen=[]
        with patch.object(AnnotationInspector,'exec',new=lambda dialog:seen.append((dialog.binding_index,dialog.oligo_text,dialog.reference_text)) or 0):
            d._inspect_binding();self.assertEqual(seen,[(1,P,reverse_complement(P))])
            d._seq.setText('T'+P[1:]);self.assertFalse(d._binding_button.isEnabled());d._inspect_binding();self.assertEqual(len(seen),1)
            d._seq.setText(P);self.assertTrue(d._binding_button.isEnabled());d._inspect_binding();self.assertEqual(len(seen),2)
        self.assertEqual(s.to_dict(),before)
    def test_sequence_double_click_edit_passes_the_active_secondary_site_to_review(self):
        from core.engine import CoreEngine
        from ui.primer_panel import _MyPrimersTab,PrimerEditDialog
        from ui.sequence_viewer import SequenceViewer
        s,p=source();core=CoreEngine();core.set_sequence(s);panel=_MyPrimersTab(core);self.addCleanup(self.dispose,panel);viewer=SequenceViewer(core);viewer.set_sequence(s);self.addCleanup(self.dispose,viewer);panel._seq_viewer=viewer
        viewer.canvas()._active_primer=p;viewer.canvas()._active_primer_site=(25,41,-1);seen=[]
        with patch.object(PrimerEditDialog,'exec',new=lambda dialog:seen.append(dialog._binding_review.selected_index) or 0):panel._edit_primer(p)
        self.assertEqual(seen,[1]);self.assertEqual(p.start,4)

if __name__=='__main__':unittest.main()
