"""Real frozen-app key events for common commands and scoped cloning navigation."""
def run(window):
    import copy
    from PySide6.QtCore import Qt,QTimer
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from ui.main_window import NAV_SEQ,NAV_CLONE
    from ui.keyboard_shortcuts import KeyboardShortcutsDialog
    original_tab=window.current_tab()
    tab=window.new_tab(Sequence(name='Generated keyboard checks',seq='ACGTTGCAAGTCCTGA'*10,topology='linear'),import_primers=False)
    window.show();window.activateWindow();QApplication.processEvents()
    before=copy.deepcopy(tab.core.sequence.to_dict());checks=[]
    try:
        for digit,index in enumerate((0,1,2,3,4,8),1):
            QTest.keyClick(window,getattr(Qt,f'Key_{digit}'),Qt.ControlModifier);QApplication.processEvents()
            assert tab.nav_index()==index
        assert tab.core.sequence.to_dict()==before
        checks.append('Ctrl+1…6 select familiar document views without changing DNA or annotations')
        tab.set_nav(NAV_SEQ);canvas=tab.seq_viewer.canvas();canvas.setFocus();QApplication.processEvents()
        observed=[];timer=QTimer(window);timer.setSingleShot(True)
        def dismiss():
            dialog=QApplication.activeModalWidget()
            if dialog is not None:observed.append(dialog.windowTitle());dialog.reject()
        timer.timeout.connect(dismiss);timer.start(100)
        QTest.keyClick(canvas,Qt.Key_R,Qt.ControlModifier);timer.stop();timer.deleteLater()
        assert observed==['Add Primer'] and tab.core.sequence.to_dict()==before
        # Modal rejection returns before native owner-window activation settles.
        # Observe focus before sending the next independent user command.
        window.activateWindow();canvas.setFocus();QApplication.processEvents()
        assert QTest.qWaitForWindowActive(window,1000),'main window must regain focus after Add Primer closes'
        QTest.keyClick(canvas,Qt.Key_E,Qt.ControlModifier);QApplication.processEvents()
        assert tab.nav_index()==2 and not tab.seq_viewer.is_edit_mode(),f'Choose Enzymes: view={tab.nav_index()}, editing={tab.seq_viewer.is_edit_mode()}'
        checks.append('Ctrl+R opens Add Primer and Ctrl+E chooses enzymes; neither silently edits DNA')
        window._focus_find();field=tab.seq_viewer._find;field.setText('ACGTTGCA');field.setFocus();QApplication.processEvents()
        QTest.keyClick(field,Qt.Key_A,Qt.ControlModifier);QTest.keyClick(field,Qt.Key_C,Qt.ControlModifier)
        assert QApplication.clipboard().text()=='ACGTTGCA'
        assert tab.core.sequence.to_dict()==before
        checks.append('native text-field Select All and Copy take priority over document shortcuts')
        tab.set_nav(NAV_CLONE);workflow=tab.cloning_panel._gibson._workflow;workflow.tabs.setCurrentIndex(0);workflow.tabs.tabBar().setFocus();QApplication.processEvents()
        QTest.keyClick(window,Qt.Key_2,Qt.ControlModifier);QApplication.processEvents()
        assert workflow.previews[0].views.currentIndex()==1 and tab.nav_index()==NAV_CLONE
        workflow.tabs.tabBar().setFocus();QTest.keyClick(window,Qt.Key_BracketRight,Qt.ControlModifier|Qt.ShiftModifier)
        assert workflow.tabs.currentIndex()==1 and tab.nav_index()==NAV_CLONE
        assert tab.core.sequence.to_dict()==before
        dialog=KeyboardShortcutsDialog(window)
        try:
            dialog.show();dialog.find.setText('Ctrl+R');QApplication.processEvents()
            assert any('Add Primer' in dialog.table.item(i,0).text() and not dialog.table.isRowHidden(i) for i in range(dialog.table.rowCount()))
            assert not dialog.grab().isNull()
        finally:dialog.close();dialog.deleteLater()
        from ui.keyboard_shortcuts import editing_command
        draft=window.new_tab();draft.set_nav(NAV_SEQ);draft.seq_viewer.canvas().setFocus();QApplication.processEvents()
        QApplication.clipboard().setText('ACGT');editing_command(window,'paste');assert draft.core.sequence is None
        draft.core.set_sequence(Sequence(seq='',topology='linear'))
        from ui.insert_bases_dialog import InsertBasesDialog
        review_errors=[];approve=QTimer(window);approve.setSingleShot(True);watchdog=QTimer(window);watchdog.setSingleShot(True)
        def accept_paste():
            current=QApplication.activeModalWidget()
            try:
                assert isinstance(current,InsertBasesDialog) and draft.core.seq_str==''
                assert current.text.toPlainText()=='ACGT';current.accept()
            except Exception as error:
                review_errors.append(str(error))
                if current is not None:current.reject()
        def cancel_stalled_review():
            review_errors.append('Paste review exceeded four seconds')
            current=QApplication.activeModalWidget()
            if current is not None:current.reject()
        approve.timeout.connect(accept_paste);watchdog.timeout.connect(cancel_stalled_review);approve.start(80);watchdog.start(4000)
        try:editing_command(window,'paste')
        finally:approve.stop();watchdog.stop();approve.deleteLater();watchdog.deleteLater()
        assert not review_errors,review_errors
        assert draft.core.seq_str=='ACGT';draft.core.undo();assert draft.core.seq_str=='';draft.core._set_dirty(False)
        checks.append('cloning view/construct shortcuts stay within workflow; searchable shortcut summary renders installed bindings')
    finally:
        tab.core._set_dirty(False)
        window._tabs.setCurrentWidget(original_tab)
    return checks
