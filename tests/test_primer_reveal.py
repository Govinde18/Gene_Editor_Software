"""Primer navigation reveals its actual label/site without changing DNA or options."""
import os,copy,unittest
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent,QRectF
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.primers import Primer
from ui.sequence_viewer import SequenceViewer
from ui.cloning_preview import CloningPreview

class PrimerRevealTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,v):v.close();v.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def viewer(self,primers,topology='linear',width=60,window_width=1500):
        v=SequenceViewer();v.resize(window_width,480);v.set_sequence(Sequence(name='Generated focus',seq='ACGT'*300,topology=topology,primers=primers));v.canvas().set_line_width(width);v.show();QTest.qWait(20);self.addCleanup(self.cleanup,v);return v,v.canvas()
    def rects(self,c):
        return [r.translated(-c.horizontalScrollBar().value(),c.line_view_y(line)) for line in range(c.n_lines) for p,arrow,label,text in c._primer_geometry(line) if c._primer_is_active(p) for r in (arrow,label)]
    def assert_visible(self,c,rect):self.assertTrue(QRectF(c.viewport().rect()).adjusted(-1,-1,1,1).contains(rect),str(rect))
    def wait_for_labels(self,c):
        stable=0
        for _ in range(100):
            QTest.qWait(10)
            stable=stable+1 if self.rects(c) and all(QRectF(c.viewport().rect()).contains(r) for r in self.rects(c)) and not c._primer_reveal_timer.isActive() else 0
            if stable>=3:return
        for r in self.rects(c):self.assert_visible(c,r)
        self.fail('Primer labels did not remain visible after deferred layout')
    def wait_for_start_label(self,c):
        stable=0
        for _ in range(100):
            QTest.qWait(10);site=c._active_primer_site
            labels=[] if site is None else [label.translated(-c.horizontalScrollBar().value(),c.line_view_y(site[0]//c._bases_per_line)) for p,arrow,label,text in c._primer_geometry(site[0]//c._bases_per_line) if c._primer_is_active(p)]
            stable=stable+1 if labels and all(QRectF(c.viewport().rect()).contains(r) for r in labels) and not c._primer_reveal_timer.isActive() else 0
            if stable>=3:return
        self.fail('Active primer start label did not settle inside the viewport')
    def test_short_two_line_site_reveals_labels_and_both_dna_rows(self):
        for strand in (1,-1):
            p=Primer(name='Across a line',sequence='ACGT'*5,start=475,end=495,strand=strand);v,c=self.viewer([p]);before=copy.deepcopy(v.sequence.to_dict());c._select_primer(p);QTest.qWait(20)
            self.wait_for_labels(c)
            for r in self.rects(c):self.assert_visible(c,r)
            for line in (7,8):
                g=c.line_geometry(line);self.assert_visible(c,QRectF(c._left-c.horizontalScrollBar().value(),c.line_view_y(line)+g.top_offset,1,2*c._ch))
            self.assertEqual(v.get_selected_range(),(475,495));self.assertEqual(v.sequence.to_dict(),before)
    def test_deep_reverse_lane_prioritises_active_label_when_block_cannot_fit(self):
        primers=[Primer(name=f'Crowded reverse {i}',sequence='ACGT'*5,start=475,end=495,strand=-1) for i in range(24)]
        v,c=self.viewer(primers);c._select_primer(primers[-1]);QTest.qWait(20)
        self.wait_for_start_label(c)
        self.assertGreater(c.line_geometry(7).height,c.viewport().height());self.assertTrue(any(QRectF(c.viewport().rect()).contains(r) for r in self.rects(c)))
        label=next(label for p,arrow,label,text in c._primer_geometry(7) if c._primer_is_active(p));self.assert_visible(c,label.translated(-c.horizontalScrollBar().value(),c.line_view_y(7)))
    def test_hidden_primers_keep_display_option_and_reveal_binding_dna(self):
        p=Primer(name='Hidden',sequence='ACGT'*5,start=475,end=495);v,c=self.viewer([p]);c.set_options(primers=False);c._select_primer(p)
        self.assertFalse(c._show_primers);self.assertEqual(v.get_selected_range(),(475,495));self.assertEqual(self.rects(c),[])
        for _ in range(100):
            QTest.qWait(10)
            if all(0<=c.line_view_y(line)+c.line_geometry(line).top_offset and c.line_view_y(line)+c.line_geometry(line).top_offset+2*c._ch<=c.viewport().height() for line in (7,8)):break
        for line in (7,8):self.assert_visible(c,QRectF(c._left,c.line_view_y(line)+c.line_geometry(line).top_offset,1,2*c._ch))
    def test_circular_site_reveals_actual_start_instead_of_distant_origin_half(self):
        p=Primer(name='Origin reverse',sequence='ACGT'*5,start=1190,end=1210,strand=-1);v,c=self.viewer([p],topology='circular');c._select_primer(p)
        self.wait_for_start_label(c)
        self.assertEqual(c._active_primer_site,(1190,1210,-1));self.assertIn(19,range(*c.visible_line_range()))
        for site,arrow,label,text in c._primer_geometry(19):
            if c._primer_is_active(site):self.assert_visible(c,label.translated(0,c.line_view_y(19)))
    def test_fixed_wide_lines_reveal_label_horizontally(self):
        p=Primer(name='Far right',sequence='ACGT'*5,start=450,end=470);v,c=self.viewer([p],width=500);c._select_primer(p)
        self.wait_for_labels(c)
        self.assertGreater(c.horizontalScrollBar().value(),0)
        for r in self.rects(c):self.assert_visible(c,r)
    def test_click_selection_does_not_move_scrollbars(self):
        p=Primer(name='Mouse',sequence='ACGT'*5,start=475,end=495);v,c=self.viewer([p]);c.scroll_to(475);old=c.verticalScrollBar().value();c._select_primer(p,scroll=False);self.assertEqual(c.verticalScrollBar().value(),old)
    def test_find_primer_uses_annotation_reveal(self):
        p=Primer(name='FindMe',sequence='ACGT'*5,start=475,end=495,strand=-1);v,c=self.viewer([p]);v._search_mode.setCurrentText('Primers');v._find.setText('FindMe');v._on_find_next()
        self.wait_for_labels(c)
        self.assertIs(c._active_primer,p)
        for r in self.rects(c):self.assert_visible(c,r)
    def preview(self):
        p=CloningPreview(coordinate_input=False);p.resize(950,650);source=Sequence(seq='ACGT'*300,primers=[Primer(name='Duplicate',sequence='ACGT'*5,start=475,end=495,strand=-1),Primer(name='Duplicate',sequence='ACGT'*5,start=800,end=820)])
        p.map.set_sequence(source);p.sync_source();p.show();QTest.qWait(20);self.addCleanup(self.cleanup,p);return p,source
    def test_lazy_preview_keeps_exact_duplicate_record_and_focus_on_tab_return(self):
        p,s=self.preview();row=next(i for i in range(p.primers.rowCount()) if p._primer_record(i) is s.primers[0]);self.assertIsNone(p.viewer);p._primer_row(row,0);p.views.setCurrentIndex(1);QTest.qWait(20);c=p.viewer.canvas()
        self.assertIs(c._active_primer,p.viewer.sequence.primers[0]);self.assertEqual(c._active_primer_site,(475,495,-1))
        self.wait_for_labels(c)
        for r in self.rects(c):self.assert_visible(c,r)
        p.views.setCurrentIndex(0);c.verticalScrollBar().setValue(0);p.views.setCurrentIndex(1);QTest.qWait(20)
        self.wait_for_labels(c)
        for r in self.rects(c):self.assert_visible(c,r)
    def test_manual_dna_selection_and_source_change_clear_pending_primer(self):
        p,s=self.preview();p._primer_row(0,0);p.views.setCurrentIndex(1);QTest.qWait(20);p.viewer.canvas().select_range(50,60);self.assertIsNone(p._selected_primer)
        p.views.setCurrentIndex(0);p.views.setCurrentIndex(1);self.assertEqual(p.viewer.get_selected_range(),(50,60))
        p._primer_row(0,0);s.primers.clear();p.sync_source();self.assertIsNone(p._selected_primer);self.assertIsNone(p.viewer.canvas()._active_primer)
    def test_narrow_fixed_line_prioritises_start_label_without_changing_site(self):
        p=Primer(name='Narrow',sequence='ACGT'*5,start=475,end=495,strand=-1);v,c=self.viewer([p],window_width=700);c._select_primer(p);QTest.qWait(20)
        self.wait_for_start_label(c)
        label=next(label for q,arrow,label,text in c._primer_geometry(7) if c._primer_is_active(q));self.assert_visible(c,label.translated(-c.horizontalScrollBar().value(),c.line_view_y(7)))
        self.assertEqual(c._active_primer_site,(475,495,-1));self.assertEqual(v.get_selected_range(),(475,495))
    def test_queued_focus_does_not_override_later_dna_selection_or_scroll_intent(self):
        p=Primer(name='Deferred',sequence='ACGT'*5,start=475,end=495);v,c=self.viewer([p]);c._select_primer(p);c.select_range(10,20);old=c.verticalScrollBar().value();QTest.qWait(20)
        self.assertEqual(c.verticalScrollBar().value(),old);self.assertIsNone(c._active_primer);self.assertEqual(v.get_selected_range(),(10,20))
        c._select_primer(p);c.verticalScrollBar().sliderPressed.emit();c.verticalScrollBar().setValue(0);QTest.qWait(20);self.assertEqual(c.verticalScrollBar().value(),0)
    def test_junction_focus_supersedes_pending_primer_and_its_outline(self):
        p,s=self.preview();p._primer_row(0,0);p.views.setCurrentIndex(1);QTest.qWait(30)
        p.focus_ranges([(20,40)]);QTest.qWait(30);c=p.viewer.canvas()
        self.assertIsNone(p._selected_primer);self.assertIsNone(c._active_primer);self.assertEqual(c.selected_ranges(),[(20,40)])
        self.assertEqual(c.first_visible_line(),0)
    def test_region_control_highlight_supersedes_a_previous_primer_choice(self):
        p,s=self.preview();p._primer_row(0,0);p.views.setCurrentIndex(1);QTest.qWait(30)
        p.map.set_selection_parts([(40,80)]);p.sync_source();QTest.qWait(30)
        self.assertIsNone(p._selected_primer);self.assertIsNone(p.viewer.canvas()._active_primer);self.assertEqual(p.viewer.get_selected_range(),(40,80))
    def test_feature_at_the_same_bases_clears_the_previous_primer_identity(self):
        from core.features import Feature
        p,s=self.preview();f=Feature(name='Same interval feature',start=475,end=495);s.features.append(f);p.sync_source()
        row=next(i for i in range(p.primers.rowCount()) if p._primer_record(i) is s.primers[0]);p._primer_row(row,0);p.views.setCurrentIndex(1);QTest.qWait(30)
        p.map.feature_clicked.emit(f);QTest.qWait(30)
        self.assertIsNone(p._selected_primer);self.assertIsNone(p.viewer.canvas()._active_primer);self.assertEqual(p.viewer.get_selected_range(),(475,495))
