"""Packaged primer focus, lazy preview identity and deferred selection checks."""
def run(window):
    import copy
    from PySide6.QtCore import Qt,QRectF
    from PySide6.QtWidgets import QApplication
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    from ui.sequence_viewer import SequenceViewer
    from ui.cloning_preview import CloningPreview
    def rectangles(canvas):
        return [rect.translated(-canvas.horizontalScrollBar().value(),canvas.line_view_y(line)) for line in range(canvas.n_lines) for p,arrow,label,text in canvas._primer_geometry(line) if canvas._primer_is_active(p) for rect in (arrow,label)]
    def wait_visible(canvas):
        stable=0
        for _ in range(100):
            QTest.qWait(10);rects=rectangles(canvas)
            stable=stable+1 if rects and all(QRectF(canvas.viewport().rect()).contains(r) for r in rects) and not canvas._primer_reveal_timer.isActive() else 0
            if stable>=3:return
        raise AssertionError('Selected primer labels did not become visible after layout')
    source=Sequence(name='Generated focus',seq='ACGT'*300,features=[Feature(name='Matching interval feature',start=475,end=495)],primers=[Primer(name='Same name',sequence='ACGT'*5,start=475,end=495,strand=-1),Primer(name='Same name',sequence='ACGT'*5,start=800,end=820)])
    before=copy.deepcopy(source.to_dict());viewer=SequenceViewer(parent=window);viewer.setWindowFlag(Qt.Window,True);viewer.resize(1500,500)
    preview=CloningPreview(parent=window,coordinate_input=False);preview.setWindowFlag(Qt.Window,True);preview.resize(950,650)
    try:
        viewer.set_sequence(source);viewer.canvas().set_line_width(60);viewer.show();QApplication.processEvents();c=viewer.canvas();c._select_primer(source.primers[0]);wait_visible(c)
        for line in (7,8):
            top=c.line_view_y(line)+c.line_geometry(line).top_offset
            assert 0<=top and top+2*c._ch<=c.viewport().height()
        checks=['short two-line primer sites reveal their label, arrow and binding DNA together when they fit']
        preview.map.set_sequence(source);preview.sync_source();preview.show();QApplication.processEvents()
        row=next(i for i in range(preview.primers.rowCount()) if preview._primer_record(i) is source.primers[0]);assert preview.viewer is None
        preview._primer_row(row,0);preview.views.setCurrentIndex(1);QApplication.processEvents();canvas=preview.viewer.canvas();wait_visible(canvas)
        assert canvas._active_primer is preview.viewer.sequence.primers[0] and canvas._active_primer_site==(475,495,-1)
        preview.views.setCurrentIndex(0);canvas.verticalScrollBar().setValue(0);preview.views.setCurrentIndex(1);wait_visible(canvas)
        checks.append('lazy cloning Sequence creation and tab return retain the chosen duplicate primer record and reveal its actual site')
        preview.focus_ranges([(20,40)]);QTest.qWait(30)
        assert preview._selected_primer is None and canvas._active_primer is None and canvas.selected_ranges()==[(20,40)]
        preview._primer_row(row,0);preview.map.feature_clicked.emit(source.features[0]);QTest.qWait(30)
        assert preview._selected_primer is None and canvas._active_primer is None and canvas.selected_ranges()==[(475,495)]
        checks.append('assembly junction and same-interval feature navigation supersede a prior primer choice and clear its pending focus and outline')
        c._select_primer(source.primers[0]);c.select_range(10,20);old=c.verticalScrollBar().value();QTest.qWait(30)
        assert c._active_primer is None and c.selected_ranges()==[(10,20)] and c.verticalScrollBar().value()==old
        assert source.to_dict()==before
        checks.append('pending primer focus is cancelled by a subsequent DNA selection without changing source data')
        return checks
    finally:viewer.close();viewer.deleteLater();preview.close();preview.deleteLater()
