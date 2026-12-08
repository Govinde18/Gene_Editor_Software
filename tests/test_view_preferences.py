import os
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
import copy,json,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from core.sequence import Sequence
from core.view_state import validate_display
from core.workspace_state import capture_tab,reference_hash,validate_workspace


class DisplayValidationTests(unittest.TestCase):
    def test_bad_preferences_are_rejected(self):
        for key,value in [('flags',{'trans':1}),('frames',[True]),('frames',[1,1]),('code',27),('orf_minimum',7),('width',20000),('color_mode','invalid'),('search',{'text':'A'*501}),('read_review',{'row':40}),('map_labels',1),('enzymes',{'set':'x','checked':[{}]})]:
            with self.subTest(key=key,value=value),self.assertRaises(ValueError):validate_display(dict(version=1,**{key:value}))
    def test_legacy_workspace_and_invalid_preferences(self):
        state=dict(reference_sha256=reference_hash('ACGT'),caret=0,ranges=[])
        self.assertEqual(validate_workspace(state,'ACGT'),state)
        state['display']=dict(version=1,frames=[9])
        with self.assertRaises(ValueError):validate_workspace(state,'ACGT')


class DisplayUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def window(self):
        from ui.main_window import MainWindow
        w=MainWindow();self.addCleanup(self.cleanup,w);return w
    def cleanup(self,w):
        from PySide6.QtCore import QCoreApplication,QEvent
        for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def configured(self,w):
        from ui.sequence_display_controls import set_color_mode
        w.core.new_sequence('Synthetic preferences','ATG'+'AAA'*30+'TAGGAATTCGGATCC','linear')
        t=w.current_tab();v=t.seq_viewer;v._set_translation_frames((-1,-2,-3));v._act_three.setChecked(True)
        v._genetic_code=2;v._orf_minimum=30;v._orf_require_start=False;v._act_orfs.setChecked(True)
        v._act_minimap.setChecked(False);v._act_comp.setChecked(False);set_color_mode(v,'GC Content')
        v._canvas.set_line_width(70);v._apply_options();v._search_mode.setCurrentText('Features');v._find.setText('synthetic')
        t.map._act_prim.setChecked(False);t.restriction_panel.restore_display_choice(dict(set='Common cloning enzymes',checked=['EcoRI','BamHI']))
        return t
    def test_native_preferences_roundtrip_without_biological_edits(self):
        from ui.view_state import capture_display
        w=self.window();t=self.configured(w);before=t.core.sequence.to_dict();before.pop('workspace',None)
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'views.gge');t.core.save(p);expected=capture_display(t);self.assertFalse(t.core.dirty)
            other=w.new_tab();other.core.load_file(p);self.assertEqual(capture_display(other),expected)
            self.assertEqual(other.seq_viewer._canvas._visible_frames,{-1,-2,-3});self.assertEqual(other.seq_viewer._canvas._genetic_code,2)
            self.assertFalse(other.seq_viewer._act_minimap.isChecked());self.assertEqual(other.seq_viewer._width_group.checkedAction().data(),70)
            after=other.core.sequence.to_dict();after.pop('workspace',None);self.assertEqual(after,before)
    def test_hidden_reads_and_review_filter_survive_native_save(self):
        from smart_tools.coverage import review_reads
        import random
        rng=random.Random(701);dna=''.join(rng.choice('ACGT') for _ in range(150))
        w=self.window();w.core.new_sequence('Reads',dna,'linear');t=w.current_tab();v=t.seq_viewer
        v.set_read_alignment(review_reads(dna,['read one','read two'],[dna[10:60],dna[70:120]]))
        v._read_alignment.selector.setCurrentIndex(2);v._read_alignment.matches.setChecked(True);v._read_alignment.highlight.setChecked(False);v._act_align.setChecked(False)
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'reads.gge');t.core.save(p);opened=w.new_tab();opened.core.load_file(p);other=opened.seq_viewer
            self.assertEqual(other._read_alignment.selector.currentIndex(),2);self.assertTrue(other._read_alignment.matches.isChecked())
            self.assertFalse(other._act_align.isChecked());self.assertTrue(other._read_alignment.isHidden());self.assertFalse(other._read_alignment.highlight.isChecked())
    def test_clean_display_only_change_is_checkpointed_and_successful_save_resets_baseline(self):
        w=self.window();w.core.new_sequence('Clean view','ACGT'*50,'linear');t=w.current_tab()
        with tempfile.TemporaryDirectory() as folder:
            manager=w.enable_recovery(str(Path(folder)/'recovery'),review=False)
            p=str(Path(folder)/'clean.gge');t.core.save(p);self.assertFalse(manager.write_document(t))
            t.seq_viewer._act_comp.setChecked(False);self.assertFalse(t.core.dirty);self.assertTrue(manager.write_document(t))
            with patch('core.file_io.project.write_project',side_effect=OSError('blocked')):
                with self.assertRaises(OSError):t.core.save(p)
            self.assertTrue(manager.write_document(t));t.core.save(p);self.assertFalse(manager.write_document(t))
            t.seq_viewer._act_comp.setChecked(True);t.core.save(str(Path(folder)/'copy.gb'));self.assertTrue(manager.write_document(t))
            manager.finish();w._recovery=None
    def test_recovery_restores_display_settings_into_independent_document(self):
        from core.recovery import RecoveryStore
        from ui.view_state import capture_display
        w=self.window();t=self.configured(w);wanted=capture_display(t)
        with tempfile.TemporaryDirectory() as folder:
            manager=w.enable_recovery(folder,review=False);self.assertTrue(manager.write_document(t));manager.store.close()
            other=RecoveryStore(folder)
            try:
                seq,_=other.read(other.discover()[0]);new=w.new_tab(sequence=seq,import_primers=False);self.assertEqual(capture_display(new),wanted)
            finally:other.close(clean=True);manager.finish();w._recovery=None
    def test_unknown_custom_enzyme_set_has_portable_selection(self):
        w=self.window();w.core.new_sequence('Portable enzymes','GAATTCCCGGATCC','linear');panel=w.current_tab().restriction_panel
        original=copy.deepcopy(panel._custom_sets);panel.restore_display_choice(dict(set='A set from another computer',checked=['EcoRI','BamHI','UnavailableEnzyme']))
        self.assertEqual(panel.checked_enzymes(),['BamHI','EcoRI']);self.assertEqual(panel.current_set(),'Saved Document Selection');self.assertEqual(panel._custom_sets,original)
        self.assertIn('Saved Document Selection',panel.set_names())
    def test_settings_do_not_leak_to_another_document(self):
        from ui.view_state import capture_display
        w=self.window();t=self.configured(w);new=w.new_tab(sequence=Sequence(seq='ATGAAATAA',topology='linear'))
        self.assertNotEqual(capture_display(t),capture_display(new));self.assertTrue(new.seq_viewer._act_minimap.isChecked());self.assertEqual(new.seq_viewer._genetic_code,1)
    def test_large_deferred_layout_restores_orfs_only(self):
        from ui.sequence_display_controls import orfs_only
        from PySide6.QtTest import QTest
        w=self.window();w.core.new_sequence('Large view','ATGAAATAA'*2400,'linear');QTest.qWait(80);t=w.current_tab();orfs_only(t.seq_viewer)
        state=capture_tab(t);seq=t.core.sequence.clone();seq.workspace=state
        other=w.new_tab(sequence=seq);QTest.qWait(100)
        self.assertTrue(other.seq_viewer._orf_only);self.assertTrue(other.seq_viewer._act_orfs.isChecked());self.assertEqual(other.seq_viewer._canvas._visible_frames,set())
