"""Displayed hybridization sites select their own DNA and retain primer identity."""
import os,random,unittest,copy
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtCore import Qt,QPoint,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.primers import Primer,reverse_complement
from core.sequence import Sequence
from core.hybridization import display_primers

class HybridizationSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def sequence(self,unbound=False):
        p='ACGTTGCAAGTC'
        primer=Primer(name='Repeated primer',sequence=p,start=-1 if unbound else 2,end=-1 if unbound else 14)
        return Sequence(seq='GG'+p+'N'*14+p+'N'*14+reverse_complement(p)+'CC',topology='linear',primers=[primer],hybridization=dict(enabled=True,min_match=12,min_tm=0)),primer
    def viewer(self,sequence):
        from ui.sequence_viewer import SequenceViewer
        v=SequenceViewer();v.resize(1100,750);v.set_sequence(sequence);v.canvas().set_line_width(100);v.show();self.app.processEvents();self.addCleanup(v.close);return v
    def point(self,c,site):
        p,a,b,row=next(entry for entry in c._primer_rows[(0,site.strand)] if entry[0] is site)
        y=c.line_geometry(0).top_offset-3-row*c._primer_row_step if site.strand==1 else c.line_geometry(0).primer_bottom_y+4+row*c._primer_row_step
        return QPoint(round((c._x_for_index(a)+c._x_for_index(b-1)+c._cw)/2),round(y))
    def test_click_alternate_and_reverse_sites_selects_clicked_region_but_edits_original(self):
        seq,original=self.sequence();v=self.viewer(seq);c=v.canvas();before=copy.deepcopy(seq.to_dict());selected=[];activated=[]
        v.primer_selected.connect(selected.append);v.primer_activated.connect(activated.append)
        sites=c._display_primers;self.assertEqual([(p.start,p.end,p.strand) for p in sites],[(2,14,1),(28,40,1),(54,66,-1)])
        for site in sites[1:]:
            point=self.point(c,site);QTest.mouseClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point)
            self.assertEqual(v.get_selected_range(),(site.start,site.end));self.assertIs(c._active_primer,original)
            QTest.mouseDClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point);self.assertIs(activated[-1],original)
        self.assertTrue(all(p is original for p in selected));self.assertEqual(seq.to_dict(),before)
    def test_unbound_original_can_select_a_displayed_hybridization_site(self):
        seq,original=self.sequence(True);v=self.viewer(seq);site=v.canvas()._display_primers[1]
        self.assertIs(v.canvas()._select_primer(site),original);self.assertEqual(v.get_selected_range(),(28,40));self.assertFalse(original.is_bound)
    def test_circular_split_keeps_full_site_metadata_and_original_identity(self):
        rng=random.Random(25025);dna=''.join(rng.choice('ACGT') for _ in range(80));p=Primer(name='origin',sequence=dna[-6:]+dna[:6],start=10,end=22)
        seq=Sequence(seq=dna,primers=[p],topology='circular',hybridization=dict(enabled=True,min_match=12,min_tm=0))
        parts=display_primers(seq,split=True);self.assertEqual(len(parts),2)
        v=self.viewer(seq)
        for part in parts:
            self.assertIs(part._original,p);self.assertEqual(part._binding_range,(74,86));self.assertEqual(part._annealed_length,12)
            self.assertIs(v.canvas()._select_primer(part),p);self.assertEqual(v.get_selected_ranges(),[(0,6),(74,80)])
    def test_duplicate_records_and_five_prime_alias_never_choose_another_primer(self):
        seq,original=self.sequence();duplicate=copy.deepcopy(original);seq.primers.append(duplicate)
        with patch('core.hybridization.binding_sites',return_value=((28,40,1,12,None,'5prime',0),)):
            sites=display_primers(seq)
        v=self.viewer(seq);self.assertIs(v.canvas()._resolve_primer(sites[1]),duplicate)
        self.assertTrue(sites[1].name.endswith('(5′ only)'));self.assertIs(v.canvas()._select_primer(sites[1]),duplicate)
        self.assertEqual(v.get_selected_range(),(28,40))
    def test_removed_source_record_does_not_fall_back_to_identical_primer(self):
        seq,p=self.sequence();site=display_primers(seq)[1];seq.primers=[copy.deepcopy(p)];v=self.viewer(seq)
        self.assertIsNone(v.canvas()._select_primer(site));self.assertEqual(v.get_selected_ranges(),[])
    def test_sequence_click_links_primer_list_and_map_without_switching_view(self):
        from ui.main_window import MainWindow,NAV_SEQ
        seq,p=self.sequence();w=MainWindow();w.core.set_sequence(seq);w.show();tab=w.current_tab();tab.set_nav(NAV_SEQ);self.app.processEvents()
        try:
            c=tab.seq_viewer.canvas();site=next(p for p in c._display_primers if p.start==28)
            c._select_primer(site,scroll=False)
            self.assertEqual(tab.nav_index(),NAV_SEQ);self.assertIs(tab.primer_panel.my_primers._selected(),p)
            self.assertEqual(tab.map.canvas._selection,(28,40));self.assertFalse(w.core.dirty)
        finally:w.core._set_dirty(False);w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_deleting_alternate_site_removes_only_source_annotation_and_undo_restores(self):
        from core.engine import CoreEngine
        from ui.sequence_viewer import SequenceViewer
        seq,p=self.sequence();core=CoreEngine();core.set_sequence(seq)
        v=SequenceViewer(core);v.set_sequence(seq);self.addCleanup(v.close);before=seq.seq
        site=next(p for p in v.canvas()._display_primers if p.start==28)
        v.canvas()._select_primer(site);self.assertTrue(v.canvas().delete_annotation_selection())
        self.assertEqual(seq.primers,[]);self.assertEqual(seq.seq,before);core.undo()
        self.assertEqual(len(core.sequence.primers),1);self.assertEqual(core.sequence.seq,before)
    def test_list_refresh_preserves_identity_across_reordering_and_clears_removed_record(self):
        from core.engine import CoreEngine
        from ui.primer_panel import PrimerPanel
        seq,p=self.sequence();duplicate=copy.deepcopy(p);seq.primers.append(duplicate)
        core=CoreEngine();core.set_sequence(seq);panel=PrimerPanel(core);self.addCleanup(panel.close)
        panel.refresh();panel.my_primers.select_primer(duplicate);seq.primers.reverse();panel.my_primers.refresh()
        self.assertIs(panel.my_primers._selected(),duplicate);self.assertEqual(panel.my_primers._table.currentRow(),0)
        seq.primers.remove(duplicate);panel.my_primers.refresh();self.assertIsNone(panel.my_primers._selected())
    def test_read_only_preview_keeps_copy_but_disables_primer_edit_actions(self):
        seq,p=self.sequence();v=self.viewer(seq);c=v.canvas();menu=c._context_menu(self.point(c,c._display_primers[1]));self.addCleanup(menu.deleteLater)
        actions={a.text():a for a in menu.actions()}
        self.assertFalse(actions['Edit Primer…'].isEnabled());self.assertFalse(actions['Delete Primer Annotation'].isEnabled())
        self.assertTrue(actions['Copy Primer (5′→3′)'].isEnabled())

if __name__=='__main__':unittest.main()
