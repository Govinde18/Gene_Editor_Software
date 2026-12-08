import os, copy, unittest
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
from core.sequence import Sequence
from core.primers import Primer, reverse_complement
from core.primer_duplex import primer_duplex

P = 'ACGTTGCAAGTCCTGA'


class PrimerDuplexTests(unittest.TestCase):
    def test_five_prime_tail_and_reverse_orientation_are_literal(self):
        for strand in (1, -1):
            s=Sequence(seq='CCCC'+(P if strand==1 else reverse_complement(P))+'GGGG',topology='linear')
            p=Primer(sequence='TTGG'+P,start=4,end=20,strand=strand)
            before=copy.deepcopy(s.to_dict());b=primer_duplex(s,p)
            self.assertEqual([x.state for x in b],['unpaired']*4+['match']*16)
            self.assertEqual(''.join(x.template for x in b),reverse_complement(P)[::-1])
            self.assertEqual([x.position for x in b[4:]],list(range(4,20)) if strand==1 else list(range(19,3,-1)))
            self.assertEqual(s.to_dict(),before)

    def test_mismatch_and_ambiguity_are_not_bonds(self):
        p=Primer(sequence=P,start=0,end=16)
        s=Sequence(seq=P[:5]+'A'+P[6:],topology='linear')
        self.assertEqual(primer_duplex(s,p)[5].state,'mismatch')
        s.seq=P[:5]+'N'+P[6:];self.assertEqual(primer_duplex(s,p)[5].state,'ambiguous')

    def test_circular_split_uses_full_footprint(self):
        s=Sequence(seq=P[8:]+'CCCC'+P[:8],topology='circular')
        p=Primer(sequence='GG'+P,start=12,end=20);p._binding_range=(12,28)
        b=primer_duplex(s,p)
        self.assertEqual([x.position for x in b[2:]],list(range(12,20))+list(range(8)))
        self.assertTrue(all(x.state=='match' for x in b[2:]))

    def test_display_only_five_prime_match_keeps_three_prime_tail(self):
        s=Sequence(seq=P,topology='linear');p=Primer(sequence=P+'TTGG',start=0,end=16)
        p._hybridization_kind='5prime'
        self.assertEqual([x.state for x in primer_duplex(s,p)],['match']*16+['unpaired']*4)

    def test_invalid_footprints_fail_explicitly(self):
        s=Sequence(seq=P,topology='linear')
        for a,b in ((-1,-1),(0,17),(4,3),(12,20)):
            with self.assertRaises(ValueError):primer_duplex(s,Primer(sequence=P,start=a,end=b))


class PrimerPreviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def dialog(self,s,p=None):
        from ui.primer_panel import PrimerEditDialog
        d=PrimerEditDialog(p,sequence=s);d.show();self.app.processEvents()
        self.addCleanup(d.deleteLater);self.addCleanup(d.close);return d

    def test_live_input_finds_tail_and_saves_shown_site_without_source_mutation(self):
        s=Sequence(seq='CCCC'+P+'GGGG',topology='linear');before=copy.deepcopy(s.to_dict())
        d=self.dialog(s);d._seq.setText('TTGG'+P);d.binding_preview.refresh()
        self.assertEqual(d.selected_binding_site(),(4,20,1))
        self.assertIn('4 unpaired',d.binding_preview.status.text())
        self.assertEqual(s.to_dict(),before);self.assertFalse(d.grab().isNull())

    def test_selection_copy_state_clears_when_switching_binding_sites(self):
        from PySide6.QtCore import Qt
        from PySide6.QtTest import QTest
        s=Sequence(seq=P+'CCCC'+reverse_complement(P),topology='linear')
        d=self.dialog(s);d._seq.setText('TTGG'+P);v=d.binding_preview;v.refresh()
        self.assertFalse(v.copy_selection.isEnabled())
        QTest.keyClick(v.view,Qt.Key_Home)
        for _ in range(3):QTest.keyClick(v.view,Qt.Key_Right,Qt.ShiftModifier)
        self.assertEqual(v.view.selected_text(),'TTGG');self.assertTrue(v.copy_selection.isEnabled())
        self.assertIn('4 primer bases',v.selection_status.text())
        v.show_site(1)
        self.assertFalse(v.copy_selection.isEnabled());self.assertEqual(v.selection_status.text(),'')

    def test_one_mismatch_option_expands_footprint(self):
        s=Sequence(seq='CCCC'+P[:5]+'A'+P[6:]+'GGGG',topology='linear')
        d=self.dialog(s);d._seq.setText(P);v=d.binding_preview
        v.minimum.setValue(8);v.mismatch.setChecked(True);v.refresh()
        self.assertEqual(d.selected_binding_site(),(4,20,1))
        self.assertIn('1 mismatched',v.status.text())
        self.assertEqual(v.view.bases[5].state,'mismatch')

    def test_reverse_and_next_site_preserve_primary(self):
        p=Primer(sequence=P,start=0,end=16)
        s=Sequence(seq=P+'CCCC'+reverse_complement(P),topology='linear',primers=[p])
        d=self.dialog(s,p);d.binding_preview.refresh();d.binding_preview.show_site(1)
        self.assertEqual(d.selected_binding_site(),(20,36,-1))
        self.assertEqual((p.start,p.end,p.strand),(0,16,1))
        self.assertTrue(all(b.state=='match' for b in d.binding_preview.view.bases))

    def test_stale_template_blocks_acceptance(self):
        s=Sequence(seq=P,topology='linear');d=self.dialog(s)
        d._seq.setText(P);s.seq='C'*16;d.accept()
        self.assertEqual(d.result(),0);self.assertIn('Template changed',d._hint.text())

    def test_add_and_edit_use_selected_site_and_are_undoable(self):
        from unittest.mock import patch
        from PySide6.QtWidgets import QDialog
        from core.engine import CoreEngine
        from ui.primer_panel import PrimerPanel
        core=CoreEngine();s=Sequence(seq=P+'CCCC'+reverse_complement(P),topology='linear');core.set_sequence(s)
        panel=PrimerPanel(core);self.addCleanup(panel.close)
        d=self.dialog(s);d._seq.setText('TTGG'+P);d.binding_preview.refresh();d.binding_preview.show_site(1)
        with patch('ui.primer_panel.PrimerEditDialog',return_value=d),patch.object(d,'exec',return_value=QDialog.Accepted):panel.my_primers._add()
        saved=core.sequence.primers[0]
        self.assertEqual((saved.start,saved.end,saved.strand),(20,36,-1));self.assertEqual(saved.sequence,'TTGG'+P)
        # Browsing a different site without changing the oligo does not relocate it.
        e=self.dialog(core.sequence,saved);e.binding_preview.refresh();e.binding_preview.show_site(0);e._name.setText('Renamed')
        with patch('ui.primer_panel.PrimerEditDialog',return_value=e),patch.object(e,'exec',return_value=QDialog.Accepted):panel.my_primers._edit_primer(saved)
        saved=core.sequence.primers[0];self.assertEqual((saved.start,saved.end,saved.strand),(20,36,-1))
        core.undo();self.assertNotEqual(core.sequence.primers[0].name,'Renamed');core.undo();self.assertEqual(core.sequence.primers,[])

    def test_ambiguous_input_is_saved_unbound_not_claimed_as_match(self):
        s=Sequence(seq=P,topology='linear');d=self.dialog(s);d._seq.setText('NN'+P)
        d.binding_preview.refresh();self.assertIsNone(d.selected_binding_site())
        self.assertIn('unavailable',d.binding_preview.status.text())

    def test_sequence_track_bases_and_raised_tails_are_clickable_without_covering_dna(self):
        from ui.sequence_viewer import SequenceViewer
        from PySide6.QtCore import QPointF
        for strand in (1,-1):
            p=Primer(sequence='TTGG'+P,name='Tail primer',start=4,end=20,strand=strand)
            s=Sequence(seq='CCCC'+(P if strand==1 else reverse_complement(P))+'GGGG',primers=[p],topology='linear')
            v=SequenceViewer();v.resize(1100,700);v.set_sequence(s);v.show();self.app.processEvents();self.addCleanup(v.close)
            c=v.canvas();shown,arrow,label,_=next(c._primer_geometry(0));items=list(c._primer_base_geometry(shown,arrow,0))
            self.assertEqual(sum(state=='match' for _,_,state in items),16)
            self.assertEqual([text for _,text,state in items if state=='unpaired'],['TTGG'])
            for rect,_,_ in items:
                self.assertIs(c._primer_at(rect.center(),0),shown)
                self.assertGreaterEqual(rect.top(),0);self.assertLess(rect.bottom(),c.line_geometry(0).height)
            self.assertIsNone(c._primer_at(QPointF(c._x_for_index(5),c.line_geometry(0).top_offset+c._ch/2),0))
            self.assertFalse(v.grab().isNull())

    def test_circular_halves_on_same_line_do_not_duplicate_bases_or_tail(self):
        from ui.sequence_viewer import SequenceViewer
        p=Primer(sequence='TTGG'+P,start=12,end=28)
        s=Sequence(seq=P[8:]+'CCCC'+P[:8],topology='circular',primers=[p])
        v=SequenceViewer();v.resize(1100,700);v.set_sequence(s);v.show();self.app.processEvents();self.addCleanup(v.close)
        c=v.canvas();items=[item for shown,arrow,_,_ in c._primer_geometry(0) for item in c._primer_base_geometry(shown,arrow,0)]
        self.assertEqual(sum(state=='match' for _,_,state in items),16)
        self.assertEqual(sum(state=='unpaired' for _,_,state in items),1)
