"""Primer visibility and color agree across real selection, history and drawing."""
import copy,unittest
from unittest.mock import patch
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor
from PySide6.QtTest import QTest
from PySide6.QtWidgets import QApplication
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer
from ui.primer_colors import primer_color
from ui.primer_panel import PrimerPanel
from ui import theme

def fixture():
    a=Primer(name='Duplicate',sequence='ACGT'*5,start=20,end=40);b=copy.deepcopy(a)
    core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*50,topology='circular',primers=[a,b]));return core,a,b

class PrimerColorCoreTests(unittest.TestCase):
    def test_exact_batch_and_duplicate_requests_use_one_undo(self):
        core,a,b=fixture();before=copy.deepcopy(core.sequence.to_dict());history=len(core.history)
        self.assertEqual(core.set_primer_color([b,b,copy.deepcopy(a)],'#9C27B0'),1)
        self.assertIsNone(a.color);self.assertEqual(b.color,'#9c27b0');self.assertEqual(len(core.history),history+1)
        self.assertEqual(core.set_primer_color([b],'#9C27B0'),0);self.assertEqual(len(core.history),history+1)
        core.undo();self.assertEqual(core.sequence.to_dict(),before);core.redo();self.assertEqual(core.sequence.primers[1].color,'#9c27b0')
    def test_reset_invalid_input_and_stale_records_do_not_change_other_data(self):
        core,a,b=fixture();before=copy.deepcopy(core.sequence.to_dict())
        for invalid in ('red','#123','transparent',15):
            with self.assertRaises(ValueError):core.set_primer_color([a],invalid)
        self.assertEqual(core.set_primer_color([copy.deepcopy(a)],'#123456'),0);self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)
        core.set_primer_color([a,b],'#123456');self.assertEqual(core.set_primer_color([a,b],None),2)
        self.assertEqual(core.sequence.to_dict(),before)
    def test_empty_document_color_action_is_safe(self):
        core=CoreEngine();self.assertEqual(core.set_primer_color([Primer()],'#123456'),0);self.assertFalse(core.dirty)

class PrimerVisibilityColorUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def panel(self):
        core,a,b=fixture();outer=PrimerPanel(core);outer.refresh();outer.resize(1100,650);outer.show();self.app.processEvents()
        self.addCleanup(outer.deleteLater);self.addCleanup(outer.close);return core,outer.my_primers,a,b
    def test_visible_columns_follow_familiar_order_with_independent_eye(self):
        core,panel,a,b=self.panel();tree=panel._table;header=tree.header()
        labels=[tree.headerItem().text(header.logicalIndex(i)) for i in range(header.count()) if not tree.isColumnHidden(header.logicalIndex(i)) and tree.headerItem().text(header.logicalIndex(i))]
        self.assertEqual(labels,['Primer','Length','Color','Binding site','Direction','Full oligo Tm'])
        self.assertIsNone(tree.topLevelItem(0).data(8,Qt.CheckStateRole));self.assertFalse(tree.topLevelItem(0).icon(8).isNull())
    def test_selected_visibility_icons_keep_contrast_in_both_themes(self):
        from PySide6.QtGui import QIcon
        from ui.view_icons import view_icon
        original=theme.is_dark();self.addCleanup(theme.set_dark,original)
        for dark in (False,True):
            theme.set_dark(dark)
            for kind in ('eye','eye_off'):
                image=view_icon(kind).pixmap(24,24,QIcon.Selected).toImage()
                visible=[image.pixelColor(x,y) for y in range(image.height()) for x in range(image.width()) if image.pixelColor(x,y).alpha()>220]
                self.assertTrue(visible)
                self.assertTrue(any(color.lightness()>180 if dark else color.lightness()<120 for color in visible))
    def test_real_eye_mouse_and_keyboard_preserve_pcr_checks(self):
        import shiboken6
        core,panel,a,b=self.panel();tree=panel._table;tree.item(1,0).setCheckState(Qt.Checked)
        item=tree.topLevelItem(1);rect=tree.visualRect(tree.model().index(1,8))
        QTest.mouseClick(tree.viewport(),Qt.LeftButton,pos=rect.center())
        self.assertTrue(shiboken6.isValid(item));self.assertTrue(a.visible);self.assertFalse(b.visible);self.assertEqual(panel._checked(),[b])
        self.app.processEvents();self.assertEqual(tree.topLevelItem(1).data(8,Qt.AccessibleTextRole),'Hidden')
        tree.setCurrentCell(1,8);QTest.keyClick(tree,Qt.Key_Space);self.assertTrue(b.visible);self.assertEqual(panel._checked(),[b])
        core.undo();self.assertFalse(core.sequence.primers[1].visible)
    def test_checked_color_action_targets_exact_record_across_filter(self):
        core,panel,a,b=self.panel();panel._table.item(1,0).setCheckState(Qt.Checked);before=copy.deepcopy(core.sequence.to_dict())
        panel._filter.setText('absent')
        with patch('ui.primer_panel.QColorDialog.getColor',return_value=QColor('#9c27b0')):panel._choose_color()
        self.assertIsNone(a.color);self.assertEqual(b.color,'#9c27b0');self.assertTrue(a.visible and b.visible)
        expected=copy.deepcopy(before);expected['primers'][1]['color']='#9c27b0';self.assertEqual(core.sequence.to_dict(),expected)
        core.undo();self.assertEqual(core.sequence.to_dict(),before)
    def test_modal_color_dialog_rechecks_exact_identity(self):
        core,panel,a,b=self.panel();panel.select_primer(b);before=copy.deepcopy(core.sequence.to_dict())
        def replace(*args):core.sequence.primers[1]=copy.deepcopy(b);return QColor('#9c27b0')
        with patch('ui.primer_panel.QColorDialog.getColor',side_effect=replace):panel._choose_color()
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)
    def test_stale_equal_eye_target_never_hides_a_replacement_record(self):
        core,panel,a,b=self.panel();core.sequence.primers[1]=copy.deepcopy(b);before=copy.deepcopy(core.sequence.to_dict())
        panel._toggle_visibility(1);self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)
    def test_custom_and_fallback_colors_survive_theme_changes_without_edits(self):
        core,panel,a,b=self.panel();a.color='#9c27b0';b.color='invalid color';before=copy.deepcopy(core.sequence.to_dict());original=theme.is_dark()
        self.addCleanup(theme.set_dark,original)
        # Exercise two actual transitions; same-theme requests intentionally no
        # longer rebuild rows to refresh manually mutated test-only records.
        theme.set_dark(True)
        for dark in (False,True):
            theme.set_dark(dark);self.app.processEvents()
            self.assertEqual(primer_color(a),'#9c27b0');self.assertEqual(primer_color(b),theme.c('primer_fwd'))
            self.assertEqual(panel._table.topLevelItem(0).data(9,Qt.DecorationRole).name(),'#9c27b0')
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)
    def test_custom_color_is_actually_painted_in_circular_linear_and_sequence_views(self):
        from ui.map_widget import MapCanvas
        from ui.sequence_viewer import SequenceViewer
        core,a,b=fixture();b.start,b.end,b.strand=100,120,-1;a.color=b.color='#9c27b0';before=copy.deepcopy(core.sequence.to_dict())
        def count_color(widget):
            image=widget.grab().toImage();target=QColor('#9c27b0').rgb()
            return sum(image.pixel(x,y)==target for y in range(image.height()) for x in range(image.width()))
        canvas=MapCanvas();canvas.set_sequence(core.sequence);canvas.resize(650,500);canvas.show();self.addCleanup(canvas.deleteLater);self.addCleanup(canvas.close)
        for mode in ('circular','linear'):
            canvas._view_mode=mode;canvas.update();self.app.processEvents();self.assertGreater(count_color(canvas),8,mode)
        viewer=SequenceViewer();viewer.resize(950,650);viewer.set_sequence(core.sequence);viewer.show();self.addCleanup(viewer.deleteLater);self.addCleanup(viewer.close)
        self.app.processEvents();self.assertGreater(count_color(viewer),8,'sequence')
        from core.pcr_plan import PCRResult
        from ui.pcr_window import AmpliconDiagram
        diagram=AmpliconDiagram();diagram.set_result(PCRResult(core.sequence,a,b,a.start,a.end,b.start,b.end));diagram.resize(950,500);diagram.show()
        self.addCleanup(diagram.deleteLater);self.addCleanup(diagram.close);self.app.processEvents()
        self.assertGreater(count_color(diagram),8,'PCR');self.assertEqual(core.sequence.to_dict(),before)

class PrimerDisplayPersistenceTests(unittest.TestCase):
    def test_native_project_keeps_colors_visibility_and_exact_duplicates(self):
        import tempfile
        from pathlib import Path
        core,a,b=fixture();a.color='#9c27b0';b.color='#336699';b.visible=False
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'colors.gge');core.save(path);loaded=CoreEngine();loaded.load_file(path)
        self.assertEqual([(p.color,p.visible) for p in loaded.sequence.primers],[('#9c27b0',True),('#336699',False)])
        self.assertEqual(loaded.seq_str,core.seq_str);self.assertEqual([(p.start,p.end,p.strand) for p in loaded.sequence.primers],[(20,40,1)]*2)
    def test_dna_sidecar_restores_matching_duplicate_display_settings(self):
        import tempfile
        from pathlib import Path
        from core.primers import load_primer_sidecar
        core,a,b=fixture();a.color='#9c27b0';b.color='#336699';b.visible=False
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'colors.dna');core.save(path);records,matches=load_primer_sidecar(path);self.assertTrue(matches)
            loaded=CoreEngine();loaded.load_file(path)
        self.assertEqual(len(loaded.sequence.primers),2)
        self.assertEqual([(p.color,p.visible) for p in loaded.sequence.primers],[('#9c27b0',True),('#336699',False)])
        self.assertEqual(loaded.seq_str,core.seq_str)
    def test_modified_primary_file_does_not_receive_stale_sidecar_display_metadata(self):
        import tempfile
        from pathlib import Path
        from core.file_io.snapgene_writer import write_snapgene
        from core.primers import load_primer_sidecar
        core,a,b=fixture();a.color='#9c27b0';b.visible=False
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'colors.dna');core.save(path)
            replacement=core.sequence.clone();replacement.comments='Changed outside the app';write_snapgene(replacement,path)
            _,matches=load_primer_sidecar(path);self.assertFalse(matches)
            loaded=CoreEngine();loaded.load_file(path)
        self.assertTrue(all(p.color is None and p.visible for p in loaded.sequence.primers));self.assertEqual(len(loaded.sequence.primers),2)
        self.assertEqual(loaded.sequence.comments,'Changed outside the app')
