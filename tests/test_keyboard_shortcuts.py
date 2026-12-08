"""Exercise real key events, focus priority and non-mutating navigation."""
import os,copy,unittest
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QLineEdit
from PySide6.QtCore import Qt,QEvent,QCoreApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from core.primers import Primer
from ui.main_window import MainWindow,NAV_MAP,NAV_SEQ,NAV_ENZ,NAV_FEAT,NAV_PRIM,NAV_HIST,NAV_CLONE


class KeyboardShortcutTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])

    def setUp(self):
        from tests.test_window_view_shortcuts import Store
        with patch('ui.main_window.QSettings',return_value=Store()):self.window=MainWindow()
        self.tab=self.window.current_tab()
        self.tab.core.set_sequence(Sequence(seq='ACGTTGCAAGTCCTGA'*10,topology='linear',features=[Feature(name='Shared feature',start=8,end=30)],primers=[Primer(name='Shared primer',sequence='ACGTTGCAAGTC',start=0,end=12)]))
        self.tab.set_nav(NAV_SEQ);self.window.show();self.window.activateWindow();self.app.processEvents()
        if self.app.platformName()=='windows':self.assertTrue(QTest.qWaitForWindowActive(self.window,2000))
        self.canvas=self.tab.seq_viewer.canvas();self.canvas.setFocus();self.app.processEvents()

    def tearDown(self):
        for i in range(self.window._tabs.count()):self.window._tabs.widget(i).core._set_dirty(False)
        self.window.close();self.window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

    def key(self,key,mods=Qt.ControlModifier,target=None):
        QTest.keyClick(target or self.app.focusWidget() or self.canvas,key,mods);self.app.processEvents()

    def test_primary_views_match_ctrl_one_through_six(self):
        before=copy.deepcopy(self.tab.core.sequence.to_dict())
        for digit,index in enumerate((NAV_MAP,NAV_SEQ,NAV_ENZ,NAV_FEAT,NAV_PRIM,NAV_HIST),1):
            self.key(getattr(Qt,f'Key_{digit}'));self.assertEqual(self.tab.nav_index(),index)
        self.assertEqual(self.tab.core.sequence.to_dict(),before)

    def test_multiple_documents_keep_view_keys_unambiguous(self):
        for _ in range(2):self.window.new_tab(Sequence(seq='ACGT'*30))
        for index in range(3):
            self.window._tabs.setCurrentIndex(index);self.window.current_tab().seq_viewer.canvas().setFocus();self.app.processEvents()
            self.key(Qt.Key_6);self.assertEqual(self.window.current_tab().nav_index(),NAV_HIST)

    def test_previous_next_view_do_not_rotate_map(self):
        rotation=self.tab.map.canvas._rotation
        self.key(Qt.Key_BracketRight);self.assertEqual(self.tab.nav_index(),NAV_ENZ)
        self.key(Qt.Key_BracketLeft);self.assertEqual(self.tab.nav_index(),NAV_SEQ)
        self.assertEqual(self.tab.map.canvas._rotation,rotation)

    def test_document_shortcuts_and_specific_document(self):
        self.window.new_tab(Sequence(seq='ACGT'*10));self.window.new_tab(Sequence(seq='TGCA'*10))
        self.window.current_tab().seq_viewer.canvas().setFocus();self.app.processEvents()
        self.key(Qt.Key_1,Qt.ControlModifier|Qt.ShiftModifier);self.assertEqual(self.window._tabs.currentIndex(),0)
        self.key(Qt.Key_BracketRight,Qt.ControlModifier|Qt.ShiftModifier);self.assertEqual(self.window._tabs.currentIndex(),1)
        self.key(Qt.Key_Tab);self.assertEqual(self.window._tabs.currentIndex(),2)

    def test_add_primer_key_never_reverse_complements_dna(self):
        before=copy.deepcopy(self.tab.core.sequence.to_dict());self.canvas.select_range(0,12)
        with patch.object(self.tab.primer_panel.my_primers,'_add') as add:
            self.key(Qt.Key_R);add.assert_called_once()
        self.assertEqual(self.tab.core.sequence.to_dict(),before)

    def test_add_feature_key_never_creates_new_tab(self):
        count=self.window._tabs.count()
        with patch.object(self.tab.feature_panel,'_add_feature') as add:
            self.key(Qt.Key_T);add.assert_called_once()
        self.assertEqual(self.window._tabs.count(),count)

    def test_choose_enzymes_key_does_not_toggle_dna_editing(self):
        self.assertFalse(self.tab.seq_viewer.is_edit_mode());self.key(Qt.Key_E)
        self.assertEqual(self.tab.nav_index(),NAV_ENZ);self.assertFalse(self.tab.seq_viewer.is_edit_mode())

    def test_find_dna_protein_and_combined_annotations(self):
        self.key(Qt.Key_F,Qt.ControlModifier|Qt.ShiftModifier)
        v=self.tab.seq_viewer;self.assertEqual(v._search_mode.currentText(),'Annotations')
        v._find.setText('Shared');self.assertEqual({kind for kind,_,_ in v._search_results},{'Feature','Primer'})
        self.key(Qt.Key_F,Qt.ControlModifier|Qt.AltModifier);self.assertEqual(v._search_mode.currentText(),'Protein')
        self.key(Qt.Key_F);self.assertEqual(v._search_mode.currentText(),'DNA')

    def test_shift_enter_previous_and_escape_reopen_find(self):
        self.window._focus_find();v=self.tab.seq_viewer;v._find.setText('ACGTTGCA')
        self.key(Qt.Key_Return,Qt.NoModifier);first=v._search_index
        self.key(Qt.Key_Return,Qt.ShiftModifier);self.assertNotEqual(v._search_index,first)
        self.key(Qt.Key_Escape,Qt.NoModifier);self.assertTrue(v._searchbar.isHidden())
        self.key(Qt.Key_F);self.assertFalse(v._searchbar.isHidden());self.assertIs(self.app.focusWidget(),v._find)

    def test_goto_focus_selects_position_field(self):
        self.key(Qt.Key_G);self.assertTrue(self.tab.seq_viewer._goto.hasFocus() or self.tab.seq_viewer._goto.isAncestorOf(self.app.focusWidget()))

    def test_copy_reverse_and_paste_reverse_leave_clipboard_intact(self):
        self.canvas.select_range(1,7);expected=self.tab.core.sequence.seq[1:7].translate(COMPLEMENT)[::-1]
        self.key(Qt.Key_C,Qt.ControlModifier|Qt.ShiftModifier);self.assertEqual(self.app.clipboard().text(),expected)
        self.canvas.set_caret(0);self.app.clipboard().setText('AACG');before=self.tab.core.seq_str
        from ui.insert_bases_dialog import InsertBasesDialog
        def approve(dialog):dialog.accept();return dialog.result()
        with patch.object(InsertBasesDialog,'exec',approve):self.key(Qt.Key_V,Qt.ControlModifier|Qt.ShiftModifier)
        self.assertEqual(self.tab.core.seq_str,'CGTT'+before);self.assertEqual(self.app.clipboard().text(),'AACG')
        self.tab.core.undo();self.assertEqual(self.tab.core.seq_str,before)

    def test_text_input_select_copy_and_undo_have_priority(self):
        self.tab.seq_viewer.focus_find();field=self.tab.seq_viewer._find;field.setText('Text sample');field.setFocus();self.app.processEvents()
        self.key(Qt.Key_A);self.key(Qt.Key_C);self.assertEqual(self.app.clipboard().text(),'Text sample')
        before=self.tab.core.seq_str;QTest.keyClicks(field,'more');self.key(Qt.Key_Z)
        self.assertEqual(field.text(),'Text sample');self.assertEqual(self.tab.core.seq_str,before)

    def test_paste_without_document_is_safe_and_empty_dna_remains_editable(self):
        from ui.keyboard_shortcuts import editing_command
        draft=self.window.new_tab();draft.set_nav(NAV_SEQ);draft.seq_viewer.canvas().setFocus();self.app.processEvents()
        self.app.clipboard().setText('ACGT');editing_command(self.window,'paste')
        self.assertIsNone(draft.core.sequence)
        draft.core.set_sequence(Sequence(seq='',topology='linear'))
        from ui.insert_bases_dialog import InsertBasesDialog
        def approve(dialog):dialog.accept();return dialog.result()
        with patch.object(InsertBasesDialog,'exec',approve):editing_command(self.window,'paste')
        self.assertEqual(draft.core.seq_str,'ACGT')
        draft.core.undo();self.assertEqual(draft.core.seq_str,'')

    def test_three_base_motion_and_shift_extension(self):
        self.canvas.set_caret(10);self.canvas.setFocus()
        self.key(Qt.Key_Right,Qt.AltModifier);self.assertEqual(self.canvas.caret(),13)
        self.key(Qt.Key_Right,Qt.AltModifier|Qt.ShiftModifier);self.assertEqual(self.canvas.selected_ranges(),[(13,16)])

    def test_width_and_amino_codes_shortcuts(self):
        width=self.canvas._bases_per_line;self.key(Qt.Key_Up);self.assertEqual(self.canvas._bases_per_line,width+1)
        self.key(Qt.Key_Down);self.assertEqual(self.canvas._bases_per_line,width)
        self.key(Qt.Key_3,Qt.ControlModifier|Qt.AltModifier);self.assertTrue(self.tab.seq_viewer._act_three.isChecked())

    def test_split_window_shortcut(self):
        self.key(Qt.Key_Slash);self.assertTrue(self.tab._split_button.isChecked())
        self.key(Qt.Key_Slash);self.assertFalse(self.tab._split_button.isChecked())

    def test_summary_filters_actual_installed_shortcuts(self):
        from ui.keyboard_shortcuts import KeyboardShortcutsDialog,menu_shortcuts
        self.window._fill_window_menu();rows=menu_shortcuts(self.window)
        self.assertIn(('Primers → Add Primer…','Ctrl+R'),rows)
        self.assertIn(('Enzymes → Choose Enzymes…','Ctrl+E'),rows)
        d=KeyboardShortcutsDialog(self.window)
        try:
            d.find.setText('Ctrl+R');visible=[r for r in range(d.table.rowCount()) if not d.table.isRowHidden(r)]
            self.assertEqual(len(visible),1);self.assertIn('Add Primer',d.table.item(visible[0],0).text())
        finally:d.close();d.deleteLater()

    def test_reopening_help_and_changing_theme_keeps_menus_alive(self):
        import shiboken6
        import ui.theme as theme
        from PySide6.QtCore import QTimer
        for _ in range(2):
            QTimer.singleShot(30,lambda:self.app.activeModalWidget().reject())
            self.window._show_shortcuts()
            QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
            self.assertTrue(shiboken6.isValid(self.window._window_menu))
            self.window._fill_window_menu()
        theme.set_dark(not theme.is_dark());self.assertTrue(shiboken6.isValid(self.window._window_menu))
        self.window.activateWindow();self.canvas.setFocus();self.app.processEvents()
        self.key(Qt.Key_E);self.assertEqual(self.tab.nav_index(),NAV_ENZ)

    def test_window_menu_has_no_duplicate_active_shortcut_bindings(self):
        from ui.keyboard_shortcuts import menu_shortcuts
        for _ in range(3):self.window._fill_window_menu()
        keys=[key.strip() for _,shortcuts in menu_shortcuts(self.window) for key in shortcuts.split(',')]
        self.assertEqual(len(keys),len(set(keys)))

    def workflow(self):
        self.tab.set_nav(NAV_CLONE);self.tab.cloning_panel._tabs.setCurrentIndex(0)
        workflow=self.tab.cloning_panel._gibson._workflow
        workflow.tabs.setCurrentIndex(0);workflow.tabs.tabBar().setFocus();self.app.processEvents();return workflow

    def test_cloning_construct_navigation_stays_inside_workflow(self):
        workflow=self.workflow();document=self.window._tabs.currentIndex()
        self.key(Qt.Key_BracketRight,Qt.ControlModifier|Qt.ShiftModifier)
        self.assertEqual(workflow.tabs.currentIndex(),1);self.assertEqual(self.window._tabs.currentIndex(),document)
        workflow.tabs.tabBar().setFocus();self.key(Qt.Key_3,Qt.ControlModifier|Qt.ShiftModifier)
        self.assertEqual(workflow.tabs.currentIndex(),2)

    def test_physical_shifted_number_and_brace_keys_move_constructs(self):
        import sys
        if sys.platform!='win32':return
        from PySide6.QtGui import QKeyEvent
        workflow=self.workflow()
        for key,native,expected in ((Qt.Key_At,0x32,1),(Qt.Key_BraceRight,0xDD,2),(Qt.Key_BraceLeft,0xDB,1)):
            event=QKeyEvent(QEvent.KeyPress,key,Qt.ControlModifier|Qt.ShiftModifier,0,native,0)
            self.app.sendEvent(workflow,event)
            self.assertEqual(workflow.tabs.currentIndex(),expected)

    def test_cloning_view_shortcuts_keep_source_document_and_method(self):
        workflow=self.workflow();preview=workflow.previews[0]
        self.key(Qt.Key_2);self.assertEqual(preview.views.currentIndex(),1);self.assertIsNotNone(preview.viewer)
        self.assertEqual(self.tab.nav_index(),NAV_CLONE)
        preview.viewer.canvas().setFocus();self.key(Qt.Key_4);self.assertTrue(preview.views.tabText(preview.views.currentIndex()).startswith('Features'))

    def test_preview_copy_uses_visible_dna_and_paste_cannot_change_source(self):
        workflow=self.workflow();preview=workflow.previews[0];preview.views.setCurrentIndex(1);self.app.processEvents()
        c=preview.viewer.canvas();c.select_range(3,11);c.setFocus();self.app.processEvents()
        before=copy.deepcopy(self.tab.core.sequence.to_dict());self.key(Qt.Key_C)
        self.assertEqual(self.app.clipboard().text(),preview.viewer.sequence.seq[3:11])
        self.app.clipboard().setText('AAAA');self.key(Qt.Key_V)
        self.assertEqual(self.tab.core.sequence.to_dict(),before)
        with patch.object(self.tab.primer_panel.my_primers,'_add') as add:
            self.key(Qt.Key_R);add.assert_not_called()

    def test_main_primer_list_copy_returns_full_ordered_oligo(self):
        self.tab.core.sequence.primers[0].sequence='TTGGACGTTGCAAGTC'
        self.tab.primer_panel.refresh();self.tab.set_nav(NAV_PRIM)
        table=self.tab.primer_panel.my_primers._table;table.setCurrentCell(0,1);table.setFocus();self.app.processEvents()
        self.key(Qt.Key_C);self.assertEqual(self.app.clipboard().text(),'TTGGACGTTGCAAGTC')

    def test_feature_table_copy_uses_selected_visible_cells(self):
        self.tab.set_nav(NAV_FEAT);table=self.tab.feature_panel._table
        table.selectRow(0);table.setFocus();self.app.processEvents()
        before=self.tab.core.seq_str;self.key(Qt.Key_C)
        self.assertIn('Shared feature',self.app.clipboard().text());self.assertEqual(self.tab.core.seq_str,before)

    def test_undo_from_primer_list_restores_annotation_change(self):
        self.tab.core.add_primer(Primer(name='Added',sequence='TTGGACGTTGCAAGTC',start=0,end=12),locate=False)
        self.tab.set_nav(NAV_PRIM);table=self.tab.primer_panel.my_primers._table
        table.setFocus();self.app.processEvents();self.key(Qt.Key_Z)
        self.assertEqual(len(self.tab.core.sequence.primers),1)

    def test_duplicate_annotation_shortcuts_preserve_sequence_and_are_undoable(self):
        sequence=self.tab.core.sequence;dna=sequence.seq
        self.tab.feature_panel.select_feature(sequence.features[0]);self.canvas.setFocus()
        self.key(Qt.Key_T,Qt.ControlModifier|Qt.ShiftModifier)
        self.assertEqual(len(self.tab.core.sequence.features),2)
        self.assertEqual(self.tab.core.sequence.features[-1].name,'Shared feature copy')
        self.tab.primer_panel.my_primers.select_primer(self.tab.core.sequence.primers[0]);self.canvas.setFocus()
        self.key(Qt.Key_R,Qt.ControlModifier|Qt.ShiftModifier)
        self.assertEqual(len(self.tab.core.sequence.primers),2);self.assertEqual(self.tab.core.seq_str,dna)
        self.tab.core.undo();self.assertEqual(len(self.tab.core.sequence.primers),1)
        self.tab.core.undo();self.assertEqual(len(self.tab.core.sequence.features),1)

    def test_select_range_dialog_uses_one_based_inclusive_coordinates(self):
        from PySide6.QtCore import QTimer
        from PySide6.QtWidgets import QDialogButtonBox
        before=self.tab.core.seq_str
        def fill():
            dialog=self.app.activeModalWidget();dialog.findChild(QLineEdit).setText('5–12')
            QTest.mouseClick(dialog.findChild(QDialogButtonBox).button(QDialogButtonBox.Ok),Qt.LeftButton)
        QTimer.singleShot(30,fill);self.window._select_range_dialog()
        self.assertEqual(self.canvas.selected_ranges(),[(4,12)]);self.assertEqual(self.tab.core.seq_str,before)

    def test_f2_toggles_edit_without_claiming_choose_enzymes_key(self):
        self.key(Qt.Key_F2,Qt.NoModifier);self.assertTrue(self.tab.seq_viewer.is_edit_mode())
        self.key(Qt.Key_F2,Qt.NoModifier);self.assertFalse(self.tab.seq_viewer.is_edit_mode())

    def test_detached_cloning_dialog_has_local_view_construct_and_amino_keys(self):
        from PySide6.QtCore import QTimer
        observed=[];before=copy.deepcopy(self.tab.core.sequence.to_dict())
        def exercise():
            dialog=self.app.activeModalWidget()
            try:
                workflow=self.tab.cloning_panel._gibson._workflow
                workflow.tabs.setCurrentIndex(0);workflow.tabs.tabBar().setFocus();self.app.processEvents()
                self.key(Qt.Key_2);observed.append(workflow.previews[0].views.currentIndex())
                viewer=workflow.previews[0].viewer
                if viewer is not None:
                    viewer.canvas().setFocus();self.key(Qt.Key_3,Qt.ControlModifier|Qt.AltModifier)
                    observed.append(viewer._act_three.isChecked())
                workflow.tabs.tabBar().setFocus();self.key(Qt.Key_2,Qt.ControlModifier|Qt.ShiftModifier)
                observed.append(workflow.tabs.currentIndex())
            finally:
                if dialog is not None:dialog.reject()
        QTimer.singleShot(80,exercise);self.window._show_cloning_tool(0)
        self.assertEqual(observed,[1,True,1]);self.assertEqual(self.tab.core.sequence.to_dict(),before)
