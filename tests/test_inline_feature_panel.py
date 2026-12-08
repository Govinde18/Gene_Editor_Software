import copy,unittest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.feature_panel import FeaturePanel


class InlineFeaturePanelTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def panel(self,features=None):
        core=CoreEngine();core.set_sequence(Sequence(seq='ATG'+'C'*9+'TAA',features=features or [Feature(name='Joined reporter',type='CDS',start=0,end=15,parts=[[0,3],[12,15]])]))
        panel=FeaturePanel(core);panel.refresh();panel.resize(1000,600);panel.show();self.app.processEvents()
        self.addCleanup(panel.deleteLater);self.addCleanup(panel.close);return core,panel
    def body(self,panel,row=0):
        item=panel._table.topLevelItem(row);item.setExpanded(True);self.app.processEvents()
        return panel._table.itemWidget(item.child(0),0)

    def test_familiar_column_order_and_lazy_joined_details(self):
        core,panel=self.panel();before=copy.deepcopy(core.sequence.to_dict());tree=panel._table
        self.assertEqual([tree.headerItem().text(i) for i in range(6)],['Feature','Location','Size','Color','Direction','Type'])
        self.assertEqual(tree.topLevelItem(0).text(2),'6 bp')
        self.assertIsNone(tree.itemWidget(tree.topLevelItem(0).child(0),0))
        text=self.body(panel).toPlainText();self.assertIn('1–3, 13–15 (6 bp)',text);self.assertIn('ATGTAA',text);self.assertIn('M*',text)
        self.assertEqual(core.sequence.to_dict(),before);self.assertFalse(core.dirty)

    def test_map_selected_feature_expands_inline_without_a_popup(self):
        core,panel=self.panel();panel.select_feature(core.sequence.features[0])
        self.assertTrue(panel._table.topLevelItem(0).isExpanded());self.assertIsNotNone(self.body(panel))
        self.assertIs(panel._selected_feature(),core.sequence.features[0])

    def test_visibility_refresh_retains_same_record_selection_and_expansion(self):
        core,panel=self.panel();feature=core.sequence.features[0];panel.select_feature(feature)
        panel._toggle_visibility(0)
        self.assertIs(panel._selected_feature(),feature);self.assertTrue(panel._table.topLevelItem(0).isExpanded())
        self.assertFalse(feature.visible);core.undo();self.assertTrue(core.sequence.features[0].visible)

    def test_html_like_names_and_notes_remain_literal(self):
        feature=Feature(name='<b>Literal name</b>',type='gene',start=0,end=6,notes='<img src="file:///example">')
        core,panel=self.panel([feature]);self.assertEqual(panel._table.topLevelItem(0).text(0),feature.name)
        self.assertIn('<img src="file:///example">',self.body(panel).toPlainText());self.assertEqual(feature.notes,'<img src="file:///example">')

    def test_invalid_location_shows_review_instead_of_wrong_length(self):
        _,panel=self.panel([Feature(name='Invalid',type='CDS',start=0,end=999)])
        self.assertEqual(panel._table.topLevelItem(0).text(2),'—')
        self.assertIn('Location unavailable',self.body(panel).toPlainText())

    def test_long_notes_stay_in_scrollable_bounded_details(self):
        feature=Feature(name='Long notes',type='gene',start=0,end=6,notes='N'*10000)
        _,panel=self.panel([feature]);body=self.body(panel)
        self.assertLessEqual(body.height(),260);self.assertTrue(body.isReadOnly());self.assertEqual(len(feature.notes),10000)
