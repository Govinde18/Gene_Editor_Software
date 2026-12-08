"""Packaged daily editing and Focus checks on generated DNA only."""
def run(window):
    import copy
    from PySide6.QtCore import QTimer,Qt,QCoreApplication,QEvent
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from ui.sequence_viewer import SequenceViewer
    from ui.insert_bases_dialog import InsertBasesDialog
    core=CoreEngine();core.set_sequence(Sequence(name='Generated daily editing',seq='ACGT'*1500,topology='circular'))
    viewer=SequenceViewer(core,parent=window);viewer.set_core(core);viewer.set_sequence(core.sequence);viewer.resize(1050,650);viewer.show();QApplication.processEvents()
    core.subscribe('sequence_edited',lambda source,command:viewer.sequence_edited(command.position));canvas=viewer.canvas();before=copy.deepcopy(core.sequence.to_dict())
    failures=[]
    def review(accept):
        dialog=QApplication.activeModalWidget()
        try:
            assert isinstance(dialog,InsertBasesDialog)
            if accept:dialog.accept()
            else:dialog.reject()
        except Exception as error:
            failures.append(str(error))
            if dialog is not None:dialog.reject()
    try:
        canvas.set_line_width(60);viewer.select_range(3010,3120);viewer.focus_region();QApplication.processEvents()
        assert canvas._focus_region.size==110 and canvas._focus_lines==[50,51] and canvas.first_visible_line()==50
        assert core.sequence.to_dict()==before and not core.dirty
        canvas.set_focus_region(5910,90);canvas._clear_annotation_selection();canvas._sel=(20,5960);canvas._selection_focus=canvas._focus_region
        assert canvas.selected_ranges()==[(20,90),(5910,5960)] and canvas.selection() is None and canvas.annotation_edit_blocked()
        assert not viewer.grab().isNull()
        viewer._focus_controls.close_focus();canvas.set_caret(0)
        QTimer.singleShot(80,lambda:review(True));assert viewer.review_bases('>Generated donor\nAAGC',reverse=True)
        assert not failures and core.seq_str=='GCTT'+before['seq'] and not viewer.is_edit_mode()
        core.undo();assert core.sequence.to_dict()==before and not core.can_undo
        core.redo();assert core.seq_str=='GCTT'+before['seq'];core.undo()
        canvas.set_caret(0);QTimer.singleShot(80,lambda:review(False));assert not viewer.review_bases('AAAA')
        assert core.sequence.to_dict()==before
        canvas.set_focus_region(3010,3120);canvas.set_caret(3120);QTest.keyClick(canvas,Qt.Key_Delete)
        assert core.sequence.to_dict()==before
        viewer.toggle_edit_mode();assert canvas._focus_region is None
        canvas.set_caret(0);QTest.keyClick(canvas,Qt.Key_T);assert core.seq_str=='T'+before['seq'];core.undo();assert core.sequence.to_dict()==before
        return ['Focused sequence regions retain source coordinates and do not modify DNA',
                'Circular focus displays both reference ends and selection excludes the hidden middle',
                'Viewing-mode insertion uses a reviewed single-record FASTA dialog with reverse complement',
                'Reviewed base insertion supports exact single-step undo and redo',
                'Cancelled edit reviews and Delete at a focus boundary leave DNA unchanged',
                'Explicit Edit mode restores the whole reference and retains direct typing']
    finally:
        viewer.close();viewer.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
