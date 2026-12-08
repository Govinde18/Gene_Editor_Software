"""Known strand declarations cannot become imaginary double-stranded cores."""
import copy
import unittest
from core.sequence import Sequence
from core.sequence_extract import extract_selection
from cloning.topo import plan_topo
from cloning.gateway import plan_gateway
from cloning.multisite import plan_multisite
from cloning.tail_cloning import plan_tail_cloning


def known_single(topology='linear'):
    source = Sequence(name='Generated single strand', seq='ACGT'*30, topology=topology)
    source.file_metadata['strandedness'] = 'single'
    return source


class StrandCloningGuardTests(unittest.TestCase):
    def test_selection_preserves_single_strand_without_fabricating_new_end_chemistry(self):
        source = known_single(); source.chemistry['left_phosphate'] = 'yes'
        before = copy.deepcopy(source.to_dict())
        selected = extract_selection(source, [(10, 50)], 'Generated selection')
        self.assertEqual(selected.seq, source.seq[10:50])
        self.assertEqual(selected.file_metadata.get('strandedness'), 'single')
        self.assertEqual(selected.chemistry.get('left_phosphate','unknown'), 'unknown')
        self.assertEqual(source.to_dict(), before)

    def test_selection_retains_explicit_double_strand_and_discards_opaque_source_archives(self):
        source = known_single(); source.file_metadata.update(strandedness='double', opaque={'unchanged': True})
        selected = extract_selection(source, [(10, 50)], 'Generated selection')
        self.assertEqual(selected.file_metadata.get('strandedness'), 'double')
        self.assertNotIn('opaque', selected.file_metadata)

    def test_topo_rejects_known_single_stranded_vector_and_donor_in_every_mode(self):
        vector = Sequence(seq='ACGT'*30, topology='linear')
        for mode, end in (('Blunt', 'Blunt'), ('TA', '3â€² A'), ('Directional', 'Blunt')):
            donor = known_single(); donor.seq = 'CACC'+donor.seq
            double_donor = donor.clone(); double_donor.file_metadata = {}
            for v, d in ((known_single(), double_donor), (vector, donor)):
                with self.subTest(mode=mode), self.assertRaisesRegex(ValueError, 'double-stranded'):
                    plan_topo(v, d.seq, mode, activated=True, insert_end=end, donor=d)

    def test_gateway_rejects_each_known_single_source_without_changing_valid_att_sources(self):
        from tests.test_expanded_cloning import gateway_sources
        for where in (0, 1):
            vector, donor, *_ = gateway_sources()
            sources = [vector, donor]; sources[where].file_metadata['strandedness'] = 'single'
            before = [copy.deepcopy(s.to_dict()) for s in sources]
            with self.assertRaisesRegex(ValueError, 'double-stranded'): plan_gateway(vector, donor, 'BP')
            self.assertEqual([s.to_dict() for s in sources], before)

    def test_multisite_rejects_any_known_single_vector_or_entry(self):
        from tests.test_expansion_workflows import MultiSiteTests
        for where in range(4):
            vector, entries = MultiSiteTests().sources()
            sources = [vector]+entries; sources[where].file_metadata['strandedness'] = 'single'
            with self.assertRaisesRegex(ValueError, 'double-stranded'):
                plan_multisite(vector, entries, ('attR4', 'attR3'),
                               [('attL4', 'attR1'), ('attL1', 'attL2'), ('attR2', 'attL3')])

    def test_ta_and_gc_reject_single_strand_circular_and_prepared_vector_cores(self):
        for method in ('TA', 'GC'):
            for prepared in (False, True):
                source = known_single('linear' if prepared else 'circular')
                with self.subTest(method=method, prepared=prepared), self.assertRaisesRegex(ValueError, 'double-stranded'):
                    plan_tail_cloning(source, 'GATC'*10, method=method, prepared_vector=prepared)

    def test_double_stranded_topo_and_tailed_core_products_still_match_literal_sequences(self):
        linear = Sequence(seq='ACGT'*30, topology='linear')
        insert = 'GATC'*10
        product, _, _ = plan_topo(linear, insert, activated=True)
        self.assertEqual(product.seq, linear.seq+insert)
        for method, first, last in (('TA', 'T', 'A'), ('GC', 'C', 'G')):
            product, _ = plan_tail_cloning(linear, insert, method=method, prepared_vector=True)
            self.assertEqual(product.seq, linear.seq+first+insert+last)

    def test_bundled_strand_guard_checks_exercise_all_legacy_planners(self):
        from core.homology_method_smoke import check_known_single_strand_rejections
        self.assertEqual(check_known_single_strand_rejections(), 7)


class StrandCloningUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app = QApplication.instance() or QApplication([])

    def dispose(self, widget):
        from PySide6.QtCore import QCoreApplication, QEvent
        widget.close(); widget.deleteLater()
        QCoreApplication.sendPostedEvents(None, QEvent.DeferredDelete)

    def test_ta_ui_rejects_a_loaded_single_stranded_donor_and_clears_old_product(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import TATab
        core = CoreEngine(); core.set_sequence(Sequence(seq='ACGT'*100, topology='circular'))
        tool = TATab(core, lambda: None); self.addCleanup(self.dispose, tool)
        donor = known_single(); tool._insert.text.setPlainText(donor.seq)
        tool._insert._source_sequence = donor
        tool._last = ('old', 'old'); tool._simulate()
        self.assertIsNone(tool._last)
        self.assertIn('double-stranded', tool._result.toPlainText())

    def test_topo_ui_keeps_selected_single_strand_identity_until_rejection(self):
        from core.engine import CoreEngine
        from ui.additional_cloning import TOPOTab
        core = CoreEngine(); core.set_sequence(Sequence(seq='ACGT'*100, topology='linear'))
        tool = TOPOTab(core, lambda: None); self.addCleanup(self.dispose, tool)
        donor = known_single(); tool._insert.text.setPlainText(donor.seq)
        tool._insert._source_sequence = donor; tool._insert.start.setValue(11)
        tool._insert.end.setValue(90); tool._activated.setChecked(True); tool._simulate()
        self.assertIsNone(tool._last)
        self.assertIn('double-stranded', tool._result.toPlainText())
