"""Packaged checks for compact annotation geometry and pixel scrolling."""
def run(window):
    from unittest.mock import patch
    from PySide6.QtWidgets import QApplication
    from PySide6.QtCore import QPointF,Qt
    from PySide6.QtTest import QTest
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    from ui.sequence_viewer import SequenceViewer
    text='ACGT'*180
    primers=[Primer(name=f'Forward {i}',sequence=text[5:25],start=5,end=25) for i in range(18)]
    primers += [Primer(name=f'Reverse {i}',sequence='GTAC'*5,start=10,end=30,strand=-1) for i in range(18)]
    features=[Feature(name=f'Coding {i}',type='CDS',start=0,end=90) for i in range(3)]
    viewer=SequenceViewer(parent=window);viewer.setWindowFlag(Qt.Window,True);viewer.resize(1050,600)
    try:
        viewer.set_sequence(Sequence(seq=text,topology='linear',features=features,primers=primers))
        canvas=viewer.canvas();canvas.set_line_width(60);viewer.show();QApplication.processEvents()
        assert canvas.line_geometry(0).height>canvas.viewport().height()
        assert canvas.line_geometry(5).coding_rows==canvas.line_geometry(5).fwd_rows==canvas.line_geometry(5).rev_rows==0
        assert canvas._line_offsets[-1]<canvas._lh*canvas.n_lines*.5
        checks=['compact sequence lines reserve only their own visible primer, feature and coding rows']
        for line in (0,4,11):
            canvas.scroll_to(line*60+7);QApplication.processEvents()
            point=QPointF(canvas._x_for_index(7)+1,canvas.line_view_y(line)+canvas.line_geometry(line).top_offset+canvas._ch/2).toPoint()
            assert canvas.viewport().rect().contains(point)
            QTest.mouseClick(canvas.viewport(),Qt.LeftButton,pos=point);assert canvas.caret()==line*60+7
        checks.append('pixel scrolling and nucleotide clicks retain biological coordinates on dense and sparse lines')
        primer,arrow,label,name=next(e for e in canvas._primer_geometry(0) if e[0].strand==-1 and e[0].name=='Reverse 17')
        canvas.ensure_line_rect_visible(0,label);QApplication.processEvents()
        point=QPointF(label.center().x()-canvas.horizontalScrollBar().value(),canvas.line_view_y(0)+label.center().y()).toPoint()
        assert canvas.viewport().rect().contains(point) and canvas._annotation_at(point)[1] is primer
        QTest.mouseClick(canvas.viewport(),Qt.LeftButton,pos=point);assert viewer.get_selected_range()==(10,30)
        checks.append('a primer label remains reachable and selectable when one annotated block exceeds the viewport')
        with patch.object(canvas,'devicePixelRatioF',return_value=1.25),patch.object(canvas,'_render_line',wraps=canvas._render_line) as render:
            canvas._cache.clear();canvas.viewport().repaint();QApplication.processEvents();first=render.call_count
            assert first>0
            canvas.viewport().repaint();QApplication.processEvents();assert render.call_count==first
        checks.append('fractional display scaling reuses unchanged sequence pixmaps instead of redrawing them')
        return checks
    finally:viewer.close();viewer.deleteLater()
