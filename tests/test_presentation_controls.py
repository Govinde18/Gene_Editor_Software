"""Presentation options preserve document state, focus and native icon scale."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QToolButton,QTreeWidgetItem,QTableWidget,QLineEdit,QPlainTextEdit
from PySide6.QtCore import Qt,QSize,QCoreApplication,QEvent
from PySide6.QtGui import QIcon
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from ui import motion,theme


class Store:
    def __init__(self):self.data={}
    def value(self,key,default=None,type=None):
        value=self.data.get(key,default)
        return type(value) if type is not None and value is not None else value
    def setValue(self,key,value):self.data[key]=value


class PresentationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def setUp(self):
        self.dark=theme.is_dark();self.reduced=motion.reduced();motion.set_reduced(False)
    def tearDown(self):motion.set_reduced(self.reduced);theme.set_dark(self.dark)
    def dispose(self,w):
        if hasattr(w,'_tabs'):
            for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def test_icons_render_at_requested_physical_density_without_oversampling(self):
        from ui.view_icons import view_icon
        for scale in (1,1.25,2,3):
            for kind in ('save','undo','redo','copy','features','primers','enzymes'):
                pixmap=view_icon(kind).pixmap(QSize(24,24),scale)
                self.assertEqual(pixmap.width(),round(24*scale));self.assertAlmostEqual(pixmap.devicePixelRatio(),scale)
                image=pixmap.toImage();self.assertTrue(any(image.pixelColor(x,y).alpha() for x in range(image.width()) for y in range(image.height())))

    def test_disabled_icons_remain_visible_and_distinct_in_both_palettes(self):
        from ui.view_icons import view_icon
        for dark in (False,True):
            theme.set_dark(dark)
            for kind in ('save','colors','copy'):
                a=view_icon(kind).pixmap(QSize(24,24),QIcon.Normal).toImage()
                b=view_icon(kind).pixmap(QSize(24,24),QIcon.Disabled).toImage()
                self.assertNotEqual(a,b)
                self.assertTrue(any(b.pixelColor(x,y).alpha() for x in range(24) for y in range(24)))

    def test_button_artwork_recolors_and_closed_widgets_release_subscriptions(self):
        import shiboken6
        from ui.view_icons import bind_button
        button=QToolButton();button.setText('Add');bind_button(button,'add');binding=button._gge_icon_binding
        before=button.icon().pixmap(24,24).toImage();theme.set_dark(not theme.is_dark())
        self.assertNotEqual(before,button.icon().pixmap(24,24).toImage())
        self.dispose(button);self.assertFalse(shiboken6.isValid(binding));theme.set_dark(not theme.is_dark())
        self.assertFalse(any(entry.owner is not None and entry.owner() is binding for entry in theme._subscribers))

    def test_reducing_motion_finishes_map_zoom_without_changing_construct(self):
        from ui.map_widget import MapCanvas
        c=MapCanvas();self.addCleanup(self.dispose,c)
        s=Sequence(seq='ACGT'*80,features=[Feature(name='Generated',start=10,end=50)])
        c.set_sequence(s);c.select_feature(s.features[0]);before=copy.deepcopy(s.to_dict())
        c.zoom(1.5);self.assertEqual(c._zoom_animation.duration(),140)
        motion.set_reduced(True)
        self.assertAlmostEqual(c._zoom,1.5);self.assertEqual(c._zoom_animation.duration(),0)
        c.zoom(1.2);self.assertAlmostEqual(c._zoom,1.8)
        c.flash(20);self.assertIsNone(c._flash_pos);self.assertEqual(s.to_dict(),before)
        self.assertIs(c._selected_feature,s.features[0])

    def test_sequence_hint_and_reduced_motion_preserve_selected_bases(self):
        from ui.sequence_viewer import SequenceViewer
        v=SequenceViewer();self.addCleanup(self.dispose,v);v.set_sequence(Sequence(seq='ACGT'*80));c=v.canvas();c.select_range(10,25)
        c.flash_position(18);self.assertEqual(c._flash_animation.duration(),280)
        motion.set_reduced(True);c.flash_position(50)
        self.assertIsNone(c._flash);self.assertEqual(c.selected_ranges(),[(10,25)])
        motion.set_reduced(False);c.flash_position(12);QTest.qWait(350)
        self.assertIsNone(c._flash);self.assertEqual(c.selected_ranges(),[(10,25)])

    def test_disclosure_motion_toggle_preserves_expansion_and_current_record(self):
        from ui.primer_record_tree import PrimerRecordTree
        tree=PrimerRecordTree(2);self.addCleanup(self.dispose,tree)
        item=QTreeWidgetItem(['Generated primer']);child=QTreeWidgetItem(['Ordered sequence']);item.addChild(child);tree.addTopLevelItem(item)
        item.setExpanded(True);tree.setCurrentItem(child)
        motion.set_reduced(True);self.assertFalse(tree.isAnimated());self.assertTrue(item.isExpanded());self.assertIs(tree.currentItem(),child)
        motion.set_reduced(False);self.assertTrue(tree.isAnimated());self.assertIs(tree.currentItem(),child)

    def window(self,store):
        from ui.main_window import MainWindow
        with patch('ui.main_window.QSettings',return_value=store):w=MainWindow()
        self.addCleanup(self.dispose,w);return w

    def test_toolbar_preferences_restore_without_changing_document_or_actions(self):
        store=Store();w=self.window(store);s=Sequence(seq='ACGT'*30);w.current_tab().core.set_sequence(s)
        before=copy.deepcopy(s.to_dict());actions=list(w._toolbar.actions())
        for mode,style in [('icons',Qt.ToolButtonIconOnly),('text',Qt.ToolButtonTextOnly),('icons_text',Qt.ToolButtonTextUnderIcon)]:
            w._set_toolbar_display(mode);self.assertEqual(w._toolbar.toolButtonStyle(),style)
            self.assertEqual(w._toolbar.actions(),actions);self.assertEqual(s.to_dict(),before)
        w._set_toolbar_display('icons');w._set_toolbar_small(False);w._set_reduced_motion(True)
        second=self.window(store)
        self.assertEqual(second._toolbar.toolButtonStyle(),Qt.ToolButtonIconOnly);self.assertEqual(second._toolbar.iconSize(),QSize(24,24))
        self.assertTrue(second._reduced_motion_act.isChecked());self.assertTrue(motion.reduced())
        self.assertEqual(s.to_dict(),before)

    def test_application_and_table_headers_use_the_same_ui_font(self):
        theme.apply();table=QTableWidget(1,1);table.setHorizontalHeaderLabels(['Generated']);table.show();self.app.processEvents()
        self.addCleanup(self.dispose,table)
        self.assertEqual(self.app.font().family(),theme.ui_family())
        self.assertEqual(table.horizontalHeader().font().family(),theme.ui_family())
        for cls in (QLineEdit,QPlainTextEdit):
            field=cls();field.setFont(theme.mono_font(10));field.ensurePolished();self.addCleanup(self.dispose,field)
            self.assertEqual(field.font().family(),theme.mono_family())

    def test_unknown_toolbar_mode_cannot_replace_existing_controls(self):
        w=self.window(Store());actions=list(w._toolbar.actions())
        with self.assertRaises(ValueError):w._set_toolbar_display('unsupported')
        self.assertEqual(w._toolbar.actions(),actions)

    def test_standalone_map_and_sequence_display_controls_align_at_upper_right(self):
        from ui.map_widget import MapWidget
        from ui.sequence_viewer import SequenceViewer
        from PySide6.QtCore import QPoint
        for widget,button in ((MapWidget(),None),(SequenceViewer(),None)):
            self.addCleanup(self.dispose,widget);widget.resize(900,650);widget.show();self.app.processEvents()
            button=widget._display_btn if hasattr(widget,'_display_btn') else widget._opt_btn
            point=button.mapTo(widget,QPoint(0,0))
            self.assertGreater(point.x(),widget.width()*.7);self.assertLess(point.y(),60)

    def test_main_document_reuses_display_control_without_an_empty_extra_row(self):
        w=self.window(Store());tab=w.current_tab();tab.core.set_sequence(Sequence(seq='ACGT'*100))
        tab.set_nav(1);w.show();self.app.processEvents()
        self.assertIs(tab.seq_viewer._opt_btn.parentWidget(),tab._nav)
        self.assertTrue(tab.seq_viewer._view_bar.isHidden())
