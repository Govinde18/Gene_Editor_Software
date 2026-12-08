"""Cloning annotation disclosures retain source identity and literal oligos."""
import copy,unittest
from unittest.mock import patch
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication,QAbstractItemView
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.cloning_preview import CloningPreview

class CloningInlineRecordTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def preview(self):
        source=Sequence(seq='ATG'+'C'*9+'TAA'+'ACGT'*75,topology='circular',features=[Feature(name='Joined reporter',type='CDS',start=0,end=15,parts=[[0,3],[12,15]],notes='<b>Literal</b>'),Feature(name='Origin record',type='gene',start=300,end=10)],primers=[Primer(name='Shared oligo',sequence='TTGG'+'ACGT'*4,start=30,end=46,tm=99,color='#9c27b0'),Primer(name='Shared oligo',sequence='CCCC'+'ACGT'*25,start=80,end=180,strand=-1,color='#1565c0')])
        preview=CloningPreview(coordinate_input=False);preview.map.set_sequence(source);preview.sync_source();preview.resize(1000,650);preview.show();self.app.processEvents()
        self.addCleanup(preview.deleteLater);self.addCleanup(preview.close);return preview,source
    def test_feature_columns_and_lazy_joined_summary_match_editor(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());tree=p.features
        self.assertEqual([tree.headerItem().text(i) for i in range(6)],['Feature','Location','Size','Color','Direction','Type'])
        self.assertEqual(tree.item(0,2).text(),'6 bp');item=tree.topLevelItem(0);self.assertIsNone(tree.itemWidget(item.child(0),0))
        item.setExpanded(True);body=tree.itemWidget(item.child(0),0)
        self.assertIn('ATGTAA',body.toPlainText());self.assertIn('M*',body.toPlainText());self.assertIn('<b>Literal</b>',body.toPlainText())
        self.assertTrue(body.isReadOnly());self.assertEqual(s.to_dict(),before)
    def test_unchanged_detail_refresh_preserves_selected_text(self):
        p,s=self.preview();item=p.features.topLevelItem(0);item.setExpanded(True);body=p.features.itemWidget(item.child(0),0);body.selectAll()
        selected=body.textCursor().selectedText();p._filter_features()
        self.assertTrue(selected);self.assertEqual(body.textCursor().selectedText(),selected)
    def test_circular_feature_location_length_and_disclosure_are_consistent(self):
        p,s=self.preview();item=p.features.topLevelItem(1);item.setExpanded(True)
        self.assertEqual(item.text(2),'25 bp');self.assertIn('301–315, 1–10',item.text(1))
        self.assertIn('25 bp',p.features.itemWidget(item.child(0),0).toPlainText())
    def test_primer_visual_order_and_full_properties_are_read_only(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());tree=p.primers;header=tree.header()
        columns=[header.logicalIndex(i) for i in range(header.count()) if not tree.isColumnHidden(header.logicalIndex(i))]
        self.assertEqual([tree.headerItem().text(i) for i in columns],['Primer','Length','Color','Binding site','Direction','Full oligo Tm'])
        row=next(i for i in range(tree.rowCount()) if p._primer_record(i) is s.primers[0]);item=tree.topLevelItem(row)
        self.assertIn(s.primers[0].sequence,item.child(0).text(0));self.assertNotEqual(item.text(6),'99.0')
        self.assertEqual(s.to_dict(),before);self.assertEqual(tree.editTriggers(),QAbstractItemView.NoEditTriggers)
        self.assertTrue(all(tree.topLevelItem(i).data(0,Qt.CheckStateRole) is None for i in range(tree.rowCount())))
    def test_copying_selected_detail_child_uses_exact_parent_record(self):
        p,s=self.preview();tree=p.primers;tree.sortItems(2,Qt.DescendingOrder)
        row=next(i for i in range(tree.rowCount()) if p._primer_record(i) is s.primers[1]);item=tree.topLevelItem(row);item.setExpanded(True)
        tree.clearSelection();tree.setCurrentItem(item.child(0));item.child(0).setSelected(True)
        with patch('ui.cloning_preview.QApplication.clipboard') as clipboard:p._copy_primer_row()
        clipboard.return_value.setText.assert_called_once_with(s.primers[1].sequence)
    def test_down_moves_to_next_record_instead_of_expanded_metadata(self):
        from PySide6.QtTest import QTest
        p,s=self.preview();p.views.setCurrentIndex(3);tree=p.primers;tree.topLevelItem(0).setExpanded(True);tree.selectRow(0);tree.setFocus()
        target=p._primer_record(1);QTest.keyClick(tree,Qt.Key_Down)
        self.assertEqual(tree.selected_record_row(),1);self.assertIs(p._primer_record(1),target);self.assertEqual(p.map._selection,(target.start,target.end))
    def test_numeric_length_sort_does_not_sort_104_before_20(self):
        p,s=self.preview();p.primers.sortItems(2,Qt.AscendingOrder)
        self.assertEqual([int(p.primers.item(i,2).text()) for i in range(2)],[20,104])
        self.assertIs(p._primer_record(1),s.primers[1])
    def test_binding_site_sort_uses_coordinates_instead_of_location_text(self):
        p,s=self.preview();s.primers[1].start,s.primers[1].end=120,220;p.sync_source();p.primers.sortItems(3,Qt.AscendingOrder)
        self.assertIs(p._primer_record(0),s.primers[0]);self.assertIs(p._primer_record(1),s.primers[1])
    def test_refresh_preserves_live_record_expansion_and_selection_across_sort(self):
        p,s=self.preview();tree=p.primers;tree.sortItems(2,Qt.DescendingOrder);row=next(i for i in range(2) if p._primer_record(i) is s.primers[0])
        tree.selectRow(row);tree.topLevelItem(row).setExpanded(True);s.primers[0].description='Updated metadata';p.sync_source()
        row=next(i for i in range(2) if p._primer_record(i) is s.primers[0]);self.assertTrue(tree.topLevelItem(row).isExpanded())
        self.assertIs(p._primer_record(tree.selected_record_row()),s.primers[0]);self.assertIn('Updated metadata',tree.topLevelItem(row).child(0).text(0))
    def test_stale_disclosure_defers_native_item_replacement(self):
        import shiboken6
        p,s=self.preview();s.features[0]=s.features[0].copy();item=p.features.topLevelItem(0);before=copy.deepcopy(s.to_dict())
        item.setExpanded(True);self.assertTrue(shiboken6.isValid(item));self.assertIsNone(p.features.itemWidget(item.child(0),0));self.assertTrue(p._record_refresh.isActive())
        self.app.processEvents();self.assertEqual(s.to_dict(),before);self.assertEqual(p.features.rowCount(),2)
    def test_expand_all_rejects_a_stale_source_before_showing_annotations(self):
        p,s=self.preview();s.features[0]=s.features[0].copy();before=copy.deepcopy(s.to_dict());p.features.expandAll()
        self.assertFalse(any(p.features.topLevelItem(i).isExpanded() for i in range(2)));self.assertTrue(p._record_refresh.isActive())
        self.assertEqual(s.to_dict(),before)
    def test_filtering_during_expansion_does_not_leave_details_transparent(self):
        from PySide6.QtTest import QTest
        p,s=self.preview();p.views.setCurrentIndex(2);item=p.features.topLevelItem(0);item.setExpanded(True)
        p.feature_filter.setText('Origin');QTest.qWait(350);p.feature_filter.clear();QTest.qWait(400)
        body=p.features.itemWidget(item.child(0),0);self.assertTrue(item.isExpanded());self.assertEqual(body.graphicsEffect().opacity(),1)
    def test_reopening_features_after_hidden_theme_change_reveals_details(self):
        from PySide6.QtTest import QTest
        from ui import theme
        original=theme.is_dark();self.addCleanup(theme.set_dark,original)
        p,s=self.preview();p.views.setCurrentIndex(2);item=p.features.topLevelItem(0);item.setExpanded(True);QTest.qWait(350)
        p.views.setCurrentIndex(3);theme.set_dark(not original);QTest.qWait(350);p.views.setCurrentIndex(2);QTest.qWait(400)
        self.assertEqual(p.features.itemWidget(item.child(0),0).graphicsEffect().opacity(),1)
    def test_expanded_cards_prepare_their_text_even_while_the_view_is_hidden(self):
        from PySide6.QtTest import QTest
        p,s=self.preview();p.hide();p.features.expandAll();QTest.qWait(450)
        for row in range(p.features.rowCount()):
            item=p.features.topLevelItem(row);body=p.features.itemWidget(item.child(0),0)
            self.assertTrue(item.isExpanded());self.assertEqual(body.graphicsEffect().opacity(),1)
    def test_collapse_during_pending_reveal_keeps_the_card_transparent(self):
        from PySide6.QtTest import QTest
        p,s=self.preview();p.views.setCurrentIndex(2);item=p.features.topLevelItem(0);item.setExpanded(True)
        body=p.features.itemWidget(item.child(0),0);item.setExpanded(False);QTest.qWait(450)
        self.assertFalse(item.isExpanded());self.assertEqual(body.graphicsEffect().opacity(),0)
    def test_map_selection_reveals_the_exact_feature_in_filtered_records(self):
        p,s=self.preview();before=copy.deepcopy(s.to_dict());p.feature_filter.setText('Joined')
        p._map_feature(s.features[1]);self.assertEqual(p.feature_filter.text(),'')
        self.assertIs(p._feature_record(p.features.selected_record_row()),s.features[1]);self.assertEqual(s.to_dict(),before)
