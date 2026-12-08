"""Display refreshes keep inspection context; changed inputs cannot inherit it."""
import unittest,copy
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.cloning_preview import CloningPreview


class PreviewReadingContextTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def dispose(self,p):
        p.close();p.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def preview(self,n=16000):
        source=Sequence(name='Generated reading context',seq=('ACGT'*((n+3)//4))[:n],topology='circular',features=[
            Feature(name='Generated coding region',type='CDS',start=100,end=1900),
            Feature(name='Generated joined region',start=3000,end=6000,parts=[[3000,3100],[5900,6000]])],primers=[
            Primer(name='Generated source primer',sequence='ACGT'*5,start=300,end=320,strand=1)])
        p=CloningPreview();p.resize(1100,700);p.map.set_sequence(source);p.views.setCurrentIndex(1);p.show();QTest.qWait(80)
        self.addCleanup(self.dispose,p);return p,source,p.viewer.canvas()

    def position(self,c):
        line=c.first_visible_line()
        return line*c._bases_per_line,c.verticalScrollBar().value()-c._line_offsets[line]

    def test_unchanged_refresh_does_not_undo_minimap_browsing_or_caret(self):
        p,s,c=self.preview();p.viewer.select_range(200,260);c.scroll_overview_to(10000)
        before=self.position(c);caret=c.caret();selected=c.selected_ranges()
        for _ in range(4):p.sync_source()
        self.assertEqual(self.position(c),before);self.assertEqual(c.caret(),caret);self.assertEqual(c.selected_ranges(),selected)

    def test_color_and_hybridization_refresh_preserves_scroll_selection_and_caret(self):
        p,s,c=self.preview();p.viewer.select_range(200,260);c.set_line_width(1000);c.scroll_overview_to(10000);c.horizontalScrollBar().setValue(100)
        selected=c.selected_ranges();caret=c.caret();before=self.position(c);horizontal=c.horizontalScrollBar().value()
        s.dna_colors.append(dict(start=50,end=70,strand=0,color='#aabbcc'));s.hybridization=dict(s.hybridization,enabled=True)
        p.sync_source();self.app.processEvents()
        self.assertEqual(self.position(c),before);self.assertEqual(c.horizontalScrollBar().value(),horizontal)
        self.assertEqual(c.caret(),caret);self.assertEqual(c.selected_ranges(),selected);self.assertTrue(p.viewer.sequence.hybridization['enabled'])

    def test_feature_recolor_retains_active_annotation_and_exact_joined_dna(self):
        p,s,c=self.preview();p.viewer.select_feature(p.viewer.sequence.features[1]);c.scroll_overview_to(11000)
        selected=c.selected_ranges();before=self.position(c);s.features[1].color='#663399';p.sync_source()
        self.assertEqual(self.position(c),before);self.assertEqual(c.selected_ranges(),selected)
        self.assertIs(c._active_feature,p.viewer.sequence.features[1]);self.assertEqual(c._active_feature.color,'#663399')

    def test_protein_selection_rebinds_only_to_the_same_coding_records(self):
        p,s,c=self.preview();key=('cds',id(p.viewer.sequence.features[0]));c._choose_protein(key,3);c._choose_protein(key,5,True)
        selected=c.selected_ranges();amino=c.selected_protein();c.scroll_overview_to(9000);before=self.position(c)
        s.features[0].color='#663399';p.sync_source()
        self.assertEqual(self.position(c),before);self.assertEqual(c.selected_ranges(),selected);self.assertEqual(c.selected_protein(),amino)
        self.assertEqual(c._protein_selection[0],('cds',id(p.viewer.sequence.features[0])))
        s.features[0].qualifiers['codon_start']='2';p.sync_source();self.assertIsNone(c._protein_selection)

    def test_selected_primer_remains_active_without_a_new_reveal_jump(self):
        p,s,c=self.preview();p._primer_row(0);QTest.qWait(50);c._cancel_primer_reveal();c.scroll_overview_to(10000)
        before=self.position(c);selected=c.selected_ranges();s.primers[0].color='#553399';p.sync_source();QTest.qWait(30)
        self.assertEqual(self.position(c),before);self.assertEqual(c.selected_ranges(),selected)
        self.assertIs(c._active_primer,p.viewer.sequence.primers[0]);self.assertFalse(c._primer_focus_requested)

    def test_identical_binding_aliases_keep_the_exact_selected_source_record(self):
        p,s,c=self.preview();alias=Primer.from_dict(s.primers[0].to_dict());alias.name='Generated binding alias';s.primers.append(alias);p.sync_source()
        row=next(row for row in range(p.primers.rowCount()) if p._primer_record(row) is alias)
        p._primer_row(row);c._cancel_primer_reveal();c.scroll_overview_to(10000);before=self.position(c)
        alias.color='#663399';p.sync_source()
        self.assertIs(p._selected_primer,alias);self.assertIs(c._active_primer,p.viewer.sequence.primers[1])
        self.assertEqual(c._active_primer.name,'Generated binding alias');self.assertEqual(self.position(c),before)

    def test_new_source_with_identical_dna_does_not_inherit_annotation_selection(self):
        p,s,c=self.preview();c._choose_protein(('cds',id(p.viewer.sequence.features[0])),3);c.scroll_overview_to(10000)
        replacement=Sequence.from_dict(s.to_dict());p.map.set_sequence(replacement);p.sync_source()
        self.assertIsNone(c._protein_selection);self.assertIsNone(c._active_feature);self.assertFalse(c.selected_ranges())
        self.assertIsNot(p._reading_source,s)

    def test_display_only_overlay_replacement_retains_the_actual_input_context(self):
        p,s,c=self.preview();p.viewer.select_range(200,260);c.scroll_overview_to(10000);before=self.position(c)
        overlay=s.clone();overlay._gge_preview_origin=s;overlay.primers.append(Primer(name='Generated planned overlay',sequence='ACGT'*5,start=600,end=620))
        # Workflow overlays retain map selection when their display copy changes.
        parts=c.selected_ranges();p.map.set_sequence(overlay);p.map.set_selection_parts(parts);p.sync_source()
        self.assertEqual(self.position(c),before);self.assertEqual(c.selected_ranges(),parts);self.assertEqual(len(p.viewer.sequence.primers),2)

    def test_new_map_target_still_navigates_instead_of_being_suppressed(self):
        p,s,c=self.preview();p.viewer.select_range(200,260);c.scroll_overview_to(10000)
        p.focus_ranges([(3000,3100),(5900,6000)])
        self.assertEqual(c.selected_ranges(),[(3000,3100),(5900,6000)])
        self.assertLess(c.first_visible_line()*c._bases_per_line,6000)

    def test_deferred_refresh_restores_context_and_rejects_an_obsolete_pending_source(self):
        p,s,c=self.preview(24000);p.viewer.select_range(200,260);c.scroll_overview_to(18000);before=self.position(c)
        s.dna_colors.append(dict(start=50,end=70,strand=0,color='#aabbcc'));p.sync_source();QTest.qWait(80)
        self.assertEqual(self.position(c),before)
        s.dna_colors.append(dict(start=80,end=90,strand=0,color='#aa0000'));p.sync_source()
        s.seq='N'+s.seq[1:];p.sync_source();QTest.qWait(80)
        self.assertEqual(p.viewer.sequence.seq,s.seq);self.assertIsNone(p._pending_reading_context)
        self.assertLess(c.first_visible_line()*c._bases_per_line,5000)
