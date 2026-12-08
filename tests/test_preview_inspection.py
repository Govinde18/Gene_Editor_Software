"""Keyboard annotation review respects visible rows, exact identity and sources."""
import copy,unittest
from unittest.mock import patch
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QWidget,QVBoxLayout,QDialog,QPushButton
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.cloning_preview import CloningPreview


class PreviewInspectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,w):w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def preview(self,parent=None):
        source=Sequence(seq='ACGT'*100,topology='circular',features=[Feature(name='Shared name',type='promoter',start=10,end=30),Feature(name='Shared name',type='CDS',start=80,end=140),Feature(name='Origin feature',type='gene',start=380,end=20)],primers=[Primer(name='Shared primer',sequence='GGGG'+'ACGT'*4,start=20,end=36),Primer(name='Shared primer',sequence='CCCC'+'ACGT'*4,start=80,end=96,strand=-1),Primer(name='Unbound',sequence='TTAAGGCC')])
        preview=CloningPreview(parent,coordinate_input=False);preview.resize(1000,650);preview.map.set_sequence(source);preview.sync_source();preview.show();self.app.processEvents();self.addCleanup(self.cleanup,preview)
        return preview,source
    def test_feature_filter_matches_type_and_region_and_hides_selection(self):
        p,s=self.preview();p.views.setCurrentIndex(2);p.features.selectRow(1)
        self.assertTrue(p.inspect_feature_button.isEnabled())
        p.feature_filter.setText('CDS 81');self.assertEqual(p.feature_count.text(),'1 of 3');self.assertFalse(p.features.isRowHidden(1))
        with patch.object(p,'inspect_feature') as inspect:p.inspect_feature_button.click()
        inspect.assert_called_once_with(s.features[1],s)
        p.feature_filter.setText('absent');self.assertFalse(p.inspect_feature_button.isEnabled());self.assertEqual(p.features.selected_record_row(),-1)

    def test_enter_inspects_exact_sorted_filtered_primer_once(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());p.views.setCurrentIndex(3)
        p.primers.sortItems(2,Qt.DescendingOrder);p.primer_filter.setText('CCCC')
        row=next(r for r in range(p.primers.rowCount()) if not p.primers.isRowHidden(r));p.primers.selectRow(row);p.primers.setFocus()
        with patch.object(p,'inspect_primer') as inspect:QTest.keyClick(p.primers,Qt.Key_Return)
        inspect.assert_called_once_with(s.primers[1],s);self.assertEqual(s.to_dict(),before)

    def test_enter_and_button_inspect_feature_without_editing(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());p.views.setCurrentIndex(2);p.features.selectRow(1);p.features.setFocus()
        with patch.object(p,'inspect_feature') as inspect:
            QTest.keyClick(p.features,Qt.Key_Return);p.inspect_feature_button.click()
        self.assertEqual(inspect.call_count,2)
        self.assertTrue(all(call.args[0] is s.features[1] for call in inspect.call_args_list));self.assertEqual(s.to_dict(),before)

    def test_arrow_keys_follow_visible_features_and_circular_parts(self):
        p,s=self.preview();p.views.setCurrentIndex(2);p.features.selectRow(0);p.features.setFocus()
        p.feature_filter.setText('gene')
        QTest.keyClick(p.features,Qt.Key_Down)
        self.assertEqual(p.features.selected_record_row(),2)
        self.assertEqual(p.map._selection_parts,[(380,400),(0,20)])
        self.assertIs(p.map._selected_feature,s.features[2])

    def test_primer_keyboard_navigation_updates_map_but_programmatic_selection_does_not(self):
        p,s=self.preview();p.views.setCurrentIndex(3);p.primers.sortItems(2,Qt.DescendingOrder)
        p.map.set_selection_parts([(200,220)]);p.primers.selectRow(0)
        self.assertEqual(p.map._selection,(200,220));p.primers.setFocus()
        QTest.keyClick(p.primers,Qt.Key_Down)
        record=p._primer_record(p.primers.currentRow())
        self.assertTrue(record.is_bound);self.assertEqual(p.map._selection,(record.start,record.end))

    def test_stale_feature_identity_blocks_navigation_and_inspection(self):
        p,s=self.preview();p.views.setCurrentIndex(2);p.features.selectRow(0)
        s.features[0]=s.features[0].copy()
        with patch.object(p,'inspect_feature') as inspect:p._inspect_feature_row(0)
        inspect.assert_not_called();self.assertFalse(p.inspect_feature_button.isEnabled());self.assertIn('Source changed',p.notice.text())
        self.assertIsNone(p.map._selected_feature)
        p.features.selectRow(0);p._feature_row(0);self.assertIs(p.map._selected_feature,s.features[0])

    def test_stale_primer_inspection_requires_reselection(self):
        p,s=self.preview();p.views.setCurrentIndex(3);p.primers.selectRow(0);s.primers[0].description='Changed'
        with patch.object(p,'inspect_primer') as inspect:p._inspect_primer_row(0)
        inspect.assert_not_called();self.assertFalse(p.inspect_primer_button.isEnabled());self.assertEqual(p.primers.selected_record_row(),-1)

    def test_empty_table_enter_cannot_accept_parent_dialog(self):
        dialog=QDialog();self.addCleanup(self.cleanup,dialog);layout=QVBoxLayout(dialog)
        p,_=self.preview(dialog);layout.addWidget(p);button=QPushButton('Assemble',dialog);button.setDefault(True);layout.addWidget(button)
        accepted=[];button.clicked.connect(lambda:accepted.append(True));dialog.show();p.views.setCurrentIndex(2);p.features.clearSelection();p.features.setFocus();self.app.processEvents()
        QTest.keyClick(p.features,Qt.Key_Return);self.assertEqual(accepted,[])
        self.addCleanup(lambda:p.setParent(None))

    def test_cloning_view_shortcuts_focus_annotation_tables(self):
        from core.engine import CoreEngine
        from ui.cloning_panel import CloningPanel
        core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'*100,features=[Feature(name='Generated',start=10,end=30)]))
        panel=CloningPanel(core);self.addCleanup(self.cleanup,panel);panel.show();panel.activateWindow();self.app.processEvents()
        workflow=panel._gibson._workflow;preview=workflow.previews[0]
        QTest.keyClick(workflow,Qt.Key_4,Qt.ControlModifier);self.assertTrue(preview.features.hasFocus())
        QTest.keyClick(workflow,Qt.Key_5,Qt.ControlModifier);self.assertTrue(preview.primers.hasFocus())

    def test_inspector_dna_and_oligo_use_monospace_in_both_palettes(self):
        from ui.annotation_inspector import AnnotationInspector
        from ui import theme
        _,source=self.preview();dialog=AnnotationInspector.for_primer(source,source.primers[1]);self.addCleanup(self.cleanup,dialog)
        original=theme.is_dark()
        try:
            for dark in (False,True):
                theme.set_dark(dark);dialog.show();self.app.processEvents()
                self.assertEqual(dialog.reference.font().family(),theme.mono_family())
                self.assertEqual(dialog.oligo.font().family(),theme.mono_family())
                self.assertEqual(dialog.oligo.toPlainText(),source.primers[1].sequence)
        finally:theme.set_dark(original)
