"""Theme changes recolor live views without rebuilding records or losing context."""
import copy
import unittest
from unittest.mock import patch
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtGui import QColor,QTextCursor,QPalette
from PySide6.QtWidgets import QApplication,QWidget,QVBoxLayout,QLabel,QLineEdit,QPushButton,QTableWidget,QTableWidgetItem
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui import theme,motion

class Store:
    def __init__(self):self.data={}
    def value(self,key,default=None,type=None):
        value=self.data.get(key,default);return type(value) if type else value
    def setValue(self,key,value):self.data[key]=value


class ThemeContinuityTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def setUp(self):
        dark=theme.is_dark();reduced=motion.reduced()
        self.addCleanup(theme.set_dark,dark);self.addCleanup(motion.set_reduced,reduced)

    def dispose(self,w):
        if hasattr(w,'_tabs'):
            for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def window(self):
        from ui.main_window import MainWindow
        with patch('ui.main_window.QSettings',return_value=Store()):w=MainWindow()
        self.addCleanup(self.dispose,w)
        source=Sequence(name='Generated palette review',seq='ACGT'*1500,
            features=[Feature(name=f'Generated feature {i}',start=i*60,end=i*60+40) for i in range(50)],
            primers=[Primer(name=f'Generated primer {i}',sequence='ACGT'*5,start=200+i*60,end=220+i*60) for i in range(12)])
        tab=w.new_tab(sequence=source);tab.core._set_dirty(False);w.resize(1300,900);w.show();self.app.processEvents()
        return w,tab

    def test_reapplying_current_theme_keeps_live_enzyme_rows_and_selection(self):
        _,tab=self.window();panel=tab.restriction_panel;panel.select_set('All enzymes')
        table=panel._table;table.selectRow(100);record=table.item(100,1)
        before=copy.deepcopy(tab.core.sequence.to_dict());checked=panel.checked_enzymes()
        with patch.object(panel,'_populate',wraps=panel._populate) as rebuild:
            theme.set_dark(theme.is_dark());self.app.processEvents();rebuild.assert_not_called()
        self.assertIs(table.item(100,1),record);self.assertEqual(table.currentRow(),100)
        self.assertEqual(panel.checked_enzymes(),checked);self.assertEqual(tab.core.sequence.to_dict(),before)

    def test_real_theme_change_keeps_enzyme_identity_scroll_and_search(self):
        from ui.main_window import NAV_ENZ
        _,tab=self.window();panel=tab.restriction_panel;panel.select_set('All enzymes');tab.set_nav(NAV_ENZ)
        table=panel._table;table.selectRow(110);table.scrollToItem(table.item(110,1));self.app.processEvents()
        selected=table.item(110,1);scroll=table.verticalScrollBar().value();name=selected.text()
        theme.toggle();self.app.processEvents()
        self.assertIs(table.item(110,1),selected);self.assertEqual(selected.text(),name)
        self.assertEqual(table.currentRow(),110);self.assertEqual(table.verticalScrollBar().value(),scroll)
        self.assertFalse(tab.core.dirty)

    def test_primer_selection_checks_and_expansion_survive_real_theme_changes(self):
        _,tab=self.window();panel=tab.primer_panel.my_primers;tree=panel._table
        record=tree.topLevelItem(2);record.setCheckState(0,Qt.Checked);record.setExpanded(True)
        tree.setCurrentCell(2,1);before=copy.deepcopy(tab.core.sequence.to_dict())
        theme.toggle();self.app.processEvents();QTest.qWait(30)
        self.assertIs(tree.topLevelItem(2),record);self.assertTrue(record.isExpanded())
        self.assertEqual(record.checkState(0),Qt.Checked);self.assertEqual(tree.currentRow(),2)
        self.assertEqual(tab.core.sequence.to_dict(),before);self.assertFalse(tab.core.dirty)

    def test_feature_records_remain_live_and_expanded_across_palette_changes(self):
        _,tab=self.window();tree=tab.feature_panel._table;record=tree.topLevelItem(0)
        record.setExpanded(True);tree.setCurrentCell(0,0);QTest.qWait(240)
        theme.toggle();self.app.processEvents();QTest.qWait(40)
        self.assertIs(tree.topLevelItem(0),record);self.assertTrue(record.isExpanded());self.assertEqual(tree.currentRow(),0)

    def test_palette_brushes_recolor_both_visible_and_hidden_edit_controls(self):
        root=QWidget();layout=QVBoxLayout(root);label=QLabel('Generated label');edit=QLineEdit('Generated entry')
        button=QPushButton('Generated action');button.setProperty('primary','true')
        for widget in (label,edit,button):layout.addWidget(widget)
        root.resize(420,180);root.show();self.addCleanup(self.dispose,root);self.app.processEvents()
        sheets=[]
        for dark in (True,False,True):
            theme.set_dark(dark);self.app.processEvents();sheets.append(self.app.styleSheet())
            image=edit.grab().toImage();scale=image.width()/edit.width()
            self.assertEqual(image.pixelColor(round((edit.width()-25)*scale),round(edit.height()/2*scale)).name(),theme.c('surface2'))
            image=button.grab().toImage();scale=image.width()/button.width()
            self.assertEqual(image.pixelColor(round(12*scale),round(button.height()/2*scale)).name(),theme.c('accent'))
            self.assertEqual(button.palette().color(QPalette.HighlightedText).name(),theme.c('accent_text'))
        self.assertEqual(sheets[0],sheets[1]);self.assertEqual(sheets[1],sheets[2])

    def test_hidden_primer_text_and_default_color_swatch_follow_the_palette(self):
        _,tab=self.window();panel=tab.primer_panel.my_primers;p=panel._rows[0]
        tab.core.set_primer_visibility([p],False);self.app.processEvents();QTest.qWait(30)
        row=next(i for i,record in enumerate(panel._rows) if record is p)
        theme.toggle();self.app.processEvents()
        item=panel._table.topLevelItem(row)
        self.assertEqual(item.foreground(1).color().name(),theme.c('text_dim'))
        from ui.primer_colors import primer_color
        self.assertEqual(item.data(9,Qt.DecorationRole).name(),primer_color(p))

    def test_existing_detail_text_selection_survives_color_only_updates_without_a_reveal_flash(self):
        from ui.feature_record_tree import FeatureRecordTree
        motion.set_reduced(True);tree=FeatureRecordTree();tree.insertRow(0);tree.add_detail_placeholder(0)
        tree.resize(550,350);tree.show();self.addCleanup(self.dispose,tree)
        parent=tree.topLevelItem(0);parent.setExpanded(True)
        text='Generated read-only details remain selectable across palette changes.'
        tree.show_details(0,'<p style="color:#aabbcc">'+text+'</p>');self.app.processEvents()
        body=tree.itemWidget(parent.child(0),0);cursor=body.textCursor();cursor.setPosition(10);cursor.setPosition(30,QTextCursor.KeepAnchor);body.setTextCursor(cursor)
        selected=body.textCursor().selectedText()
        with patch.object(tree,'_queue_reveal',wraps=tree._queue_reveal) as reveal:
            tree.show_details(0,'<p style="color:#112233">'+text+'</p>');reveal.assert_not_called()
        self.assertEqual(body.textCursor().selectedText(),selected);self.assertEqual(body.graphicsEffect().opacity(),1.)

    def test_a_same_theme_request_repairs_an_explicitly_removed_stylesheet(self):
        self.app.setStyleSheet('');theme.set_dark(theme.is_dark())
        self.assertEqual(self.app.styleSheet(),theme.stylesheet())

    def test_history_snapshot_selection_and_scene_identity_survive_theme_changes(self):
        from core.commands import InsertCommand
        _,tab=self.window();tab.core.checkpoint_construct('Generated earlier step')
        tab.core.do(InsertCommand(15,'ACGT'));tab.core.checkpoint_construct('Generated later step')
        panel=tab.history_panel;node=tab.core.experiment_history['nodes'][0]
        box=next(item for item in panel._scene.items() if item.data(0)==node['id']);box.setSelected(True)
        self.assertTrue(panel._restore.isEnabled());before=copy.deepcopy(tab.core.experiment_history)
        with patch.object(panel,'_refresh_graph',wraps=panel._refresh_graph) as rebuild:
            theme.toggle();self.app.processEvents();rebuild.assert_not_called()
        self.assertIn(box,panel._scene.selectedItems());self.assertEqual(panel._selected_id,node['id'])
        self.assertTrue(panel._restore.isEnabled());self.assertEqual(tab.core.experiment_history,before)

    def test_empty_history_guidance_is_readable_in_both_palettes(self):
        from PySide6.QtWidgets import QGraphicsTextItem
        _,tab=self.window();panel=tab.history_panel;panel.core.experiment_history={'nodes':[],'active':None};panel._refresh_graph()
        for dark in (True,False):
            theme.set_dark(dark);self.app.processEvents()
            labels=[item for item in panel._scene.items() if isinstance(item,QGraphicsTextItem)]
            self.assertTrue(labels);self.assertTrue(all(item.defaultTextColor().name()==theme.c('text') for item in labels))

    def test_open_primer_summary_retains_selected_text_and_tracks_new_colors(self):
        _,tab=self.window();panel=tab.primer_panel.my_primers;panel._table.setCurrentCell(0,1)
        panel._show_detail(panel._rows[0]);panel._detail.setSelection(3,20);selected=panel._detail.selectedText()
        theme.toggle();self.app.processEvents()
        self.assertEqual(panel._detail.selectedText(),selected);self.assertIn(theme.c('text_dim'),panel._detail.text())
