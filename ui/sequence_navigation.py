"""Coordinate ruler, range selection and held-edge sequence selection."""
import re
from PySide6.QtCore import Qt,QObject,QTimer,QPoint,QRectF
from PySide6.QtGui import QPainter,QColor,QPen
from PySide6.QtWidgets import QWidget,QDialog,QVBoxLayout,QLabel,QLineEdit,QDialogButtonBox
import ui.theme as theme


class SequenceRuler(QWidget):
    def __init__(self,canvas):
        super().__init__(canvas);self.canvas=canvas;self.setFixedHeight(22)
        self.setAccessibleName('Sequence coordinate ruler');self.setToolTip('Base coordinates for the first visible sequence row. Click to position the caret.')
        canvas.verticalScrollBar().valueChanged.connect(lambda *_:self.update());canvas.horizontalScrollBar().valueChanged.connect(lambda *_:self.update())
        canvas.selection_changed.connect(lambda *_:self.update());canvas.caret_moved.connect(lambda *_:self.update());theme.subscribe(self.update)
        canvas.setViewportMargins(0,22,0,0);self.show()

    def position(self):
        r=self.canvas.viewport().geometry();self.setGeometry(r.x(),r.y()-22,r.width(),22);self.raise_();self.update()

    def paintEvent(self,event):
        c=self.canvas;p=QPainter(self);p.fillRect(self.rect(),QColor(theme.c('surface')))
        if c.sequence is None or not c.n_lines:return
        start=c.first_visible_line()*c._bases_per_line;count=min(c._bases_per_line,len(c.sequence)-start)
        offset=c.horizontalScrollBar().value();left=c._x_for_index(0)-offset;right=c._x_for_index(count-1)+c._cw-offset
        p.setPen(QPen(QColor(theme.c('accent')),1));p.drawLine(left,3,right,3);p.setFont(theme.mono_font(8))
        for index in range(count+1):
            x=c._x_for_index(index)-offset
            if x<0 or x>self.width():continue
            major=index%10==0;medium=index%5==0
            p.setPen(QPen(QColor(theme.c('accent')),1));p.drawLine(x,3,x,9 if major else 7 if medium else 5)
            if major and index:
                p.setPen(QColor(theme.c('text_dim')));p.drawText(QRectF(x-30,8,60,14),Qt.AlignHCenter,str(start+index))

    def mousePressEvent(self,event):
        c=self.canvas
        if event.button()!=Qt.LeftButton or c.sequence is None or not c.n_lines:return
        line=c.first_visible_line();point=QPoint(round(event.position().x()),round(c.line_view_y(line)+c.line_geometry(line).top_offset))
        pos=c._pos_at(point);c.setFocus()
        if event.modifiers()&Qt.ShiftModifier:
            anchor=c._anchor if c._anchor is not None else c.caret();c._clear_annotation_selection();c._anchor=anchor;c._caret=pos;c._sel=(min(anchor,pos),max(anchor,pos))
            c._selection_focus=c._focus_region;c._emit_selection()
        else:c.set_caret(pos,scroll=False)


class SelectionEdgeScroll(QObject):
    """Continue a DNA selection while the pointer is held near/outside an edge."""
    def __init__(self,canvas):
        super().__init__(canvas);self.canvas=canvas;self.point=None;self.source=None
        self.timer=QTimer(self);self.timer.setInterval(30);self.timer.timeout.connect(self.tick)

    def track(self,point):
        c=self.canvas;self.point=QPoint(point);self.source=c.sequence
        if c._dragging and (point.y()<18 or point.y()>c.viewport().height()-18 or point.x()<0 or point.x()>c.viewport().width()):
            if not self.timer.isActive():self.timer.start()
        else:self.timer.stop()

    def stop(self):self.timer.stop();self.point=None;self.source=None

    def tick(self):
        c=self.canvas;point=self.point
        if point is None or not c._dragging or c.sequence is not self.source or c._anchor is None or not c.isVisible():self.stop();return
        width=c.viewport().width();height=c.viewport().height()
        def delta(value,extent,edge):
            if value<edge:return -min(90,max(3,(edge-value)//2))
            if value>extent-edge:return min(90,max(3,(value-extent+edge)//2))
            return 0
        vs=c.verticalScrollBar();hs=c.horizontalScrollBar()
        vs.setValue(vs.value()+delta(point.y(),height,18));hs.setValue(hs.value()+delta(point.x(),width,0))
        pos=c._pos_at(QPoint(max(0,min(width-1,point.x())),max(0,min(height-1,point.y()))))
        c._sel=(min(c._anchor,pos),max(c._anchor,pos));c._caret=pos;c._emit_selection()


def select_coordinates(viewer):
    source=viewer.sequence
    if source is None or not len(source):return
    bases=source.seq;circular=source.is_circular
    dialog=QDialog(viewer);dialog.setWindowTitle('Select Range');layout=QVBoxLayout(dialog)
    text='Enter inclusive base positions, for example 25–120.'
    if circular:text+=' Use a start after the end to select across the circular origin.'
    hint=QLabel(text);hint.setWordWrap(True);layout.addWidget(hint)
    field=QLineEdit();field.setPlaceholderText('Start – End');ranges=viewer.get_selected_ranges()
    if len(ranges)==1:field.setText(f'{ranges[0][0]+1}–{ranges[0][1]}')
    layout.addWidget(field);error=QLabel();error.setWordWrap(True);layout.addWidget(error)
    buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);layout.addWidget(buttons)
    def apply():
        if viewer.sequence is not source or source.seq!=bases or source.is_circular!=circular:error.setText('Document changed. Reopen Select Range.');return
        match=re.fullmatch(r'\s*(\d+)\s*(?:-|–|\.\.|:)\s*(\d+)\s*',field.text())
        if match:
            from core.cloning_regions import region_intervals
            try:parts=region_intervals(len(source),*map(int,match.groups()),circular)
            except ValueError as exc:error.setText(str(exc));return
            c=viewer.canvas();c._clear_annotation_selection();c._select_parts(parts);c.scroll_to(parts[0][0]);dialog.accept();return
        error.setText(f'Enter a range within 1–{len(source):,}.')
    buttons.accepted.connect(apply);buttons.rejected.connect(dialog.reject);field.selectAll();field.setFocus()
    try:
        if dialog.exec()==QDialog.Accepted:viewer.canvas().setFocus()
    finally:dialog.deleteLater()
