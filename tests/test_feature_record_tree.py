import unittest
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication,QTreeWidgetItem
from PySide6.QtWidgets import QAbstractItemView
from PySide6.QtTest import QTest
from ui.feature_record_tree import FeatureRecordTree
from ui import motion


class FeatureRecordTreeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def tree(self):
        tree=FeatureRecordTree();tree.resize(800,500)
        item=QTreeWidgetItem(['Generated feature','1–9','9 bp','','→','CDS']);tree.addTopLevelItem(item);tree.add_detail_placeholder(0)
        tree.show();self.app.processEvents();self.addCleanup(tree.deleteLater);self.addCleanup(tree.close)
        return tree,item

    def test_details_are_lazy_read_only_and_bounded(self):
        tree,item=self.tree();child=item.child(0);self.assertIsNone(tree.itemWidget(child,0))
        tree.details_requested.connect(lambda row:tree.show_details(row,'<b>Notes:</b> '+'text '*3000))
        item.setExpanded(True);self.app.processEvents();body=tree.itemWidget(child,0)
        self.assertIsNotNone(body);self.assertTrue(body.isReadOnly());self.assertLessEqual(body.height(),260)
        self.assertFalse(body.openLinks());self.assertFalse(body.openExternalLinks())

    def test_disclosure_does_not_change_record_data_and_motion_preference_applies(self):
        tree,item=self.tree();before=[item.text(i) for i in range(6)];original=motion.reduced()
        try:
            motion.set_reduced(True);self.assertFalse(tree.isAnimated());item.setExpanded(True)
            motion.set_reduced(False);self.assertTrue(tree.isAnimated());self.assertTrue(item.isExpanded())
            self.assertEqual([item.text(i) for i in range(6)],before)
        finally:motion.set_reduced(original)

    def test_detail_child_cannot_be_selected_as_another_annotation(self):
        tree,item=self.tree();self.assertFalse(item.child(0).flags() & Qt.ItemIsSelectable)
        tree.setCurrentItem(item);item.setSelected(True);item.setExpanded(True)
        self.assertEqual(tree.currentRow(),0);self.assertEqual(tree.rowCount(),1)

    def test_expansion_text_never_paints_across_following_rows(self):
        tree,item=self.tree();tree.addTopLevelItem(QTreeWidgetItem(['Following record']))
        tree.details_requested.connect(lambda row:tree.show_details(row,'<b>Notes</b><br>'+'text<br>'*12))
        item.setExpanded(True);body=tree.itemWidget(item.child(0),0)
        if tree.isAnimated():self.assertEqual(body.graphicsEffect().opacity(),0)
        for _ in range(60):
            self.app.processEvents()
            if tree.state()==QAbstractItemView.AnimatingState:self.assertEqual(body.graphicsEffect().opacity(),0)
            if body.graphicsEffect().opacity()==1:
                bottom=body.mapTo(tree.viewport(),body.rect().bottomLeft()).y()
                self.assertLessEqual(bottom,tree.visualItemRect(tree.topLevelItem(1)).top()+2)
            if not tree._reveal_timer.isActive():break
            QTest.qWait(20)
        self.assertEqual(body.graphicsEffect().opacity(),1)
        item.setExpanded(False);self.assertEqual(body.graphicsEffect().opacity(),0)

    def test_reduced_motion_reveals_without_a_transition_wait(self):
        tree,item=self.tree();original=motion.reduced()
        try:
            motion.set_reduced(True);tree.details_requested.connect(lambda row:tree.show_details(row,'Details'))
            item.setExpanded(True);body=tree.itemWidget(item.child(0),0)
            self.assertEqual(body.graphicsEffect().opacity(),1);self.assertFalse(tree._reveal_timer.isActive())
        finally:motion.set_reduced(original)
