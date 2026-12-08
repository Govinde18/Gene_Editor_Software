"""Annotated sequence overview with click navigation and viewport dragging."""
from PySide6.QtWidgets import QWidget,QToolTip
from PySide6.QtCore import Signal,Qt,QRectF,QPointF,QEvent
from PySide6.QtGui import QPainter,QColor,QPen
import ui.theme as theme

class SequenceMinimap(QWidget):
    position_clicked=Signal(int)
    viewport_requested=Signal(int)
    def __init__(self,canvas):
        super().__init__();self.canvas=canvas;self.setFixedHeight(32)
        self.setMouseTracking(True);self.setFocusPolicy(Qt.StrongFocus)
        self._press_point=None;self._dragging=False;self._grab_bases=0;self._gesture_source=None
        self._preview_enabled=True
        self.setAccessibleName('Sequence overview')
        self.setAccessibleDescription('Click to position the caret. Drag the viewport or use arrows, Page Up, Page Down, Home and End to browse without changing the selected DNA.')
        self.setToolTip('Click to jump. Drag the viewport to browse without changing the selected DNA. Arrow and Page keys, Home and End also move the viewport.')
        canvas.verticalScrollBar().valueChanged.connect(lambda *_:self.update())
        canvas.caret_moved.connect(lambda *_:self.update())
        canvas.selection_changed.connect(lambda *_:self.update())
        theme.subscribe(self.update)

    def _n(self):return len(self.canvas.sequence) if self.canvas.sequence is not None else 0
    def _x(self,base):return 1+base/max(1,self._n())*max(1,self.width()-2)
    def _base(self,x):return min(max(0,self._n()-1),max(0,int((x-1)/max(1,self.width()-2)*self._n())))
    def _visible_bases(self):
        a,b=self.canvas.visible_line_range();width=self.canvas._bases_per_line
        return min(self._n(),a*width),min(self._n(),b*width)
    def _viewport_rect(self):
        first,last=self._visible_bases();x=self._x(first)
        width=max(6,self._x(last)-x)
        return QRectF(min(x,max(1,self.width()-1-width)),1,min(max(1,self.width()-2),width),28)
    def _intervals(self,start,end):
        n=self._n()
        if end>n:return [(start,n),(0,min(n,end-n))]
        if start>end and self.canvas.sequence.is_circular:return [(start,n),(0,end)]
        return [(start,end)]

    def set_preview_enabled(self,enabled):
        self._preview_enabled=bool(enabled)
        if not self._preview_enabled:QToolTip.hideText()

    def hide_preview(self):QToolTip.hideText()

    def _preview_text(self,base):
        from html import escape
        from ui.sequence_selection import feature_ranges
        seq=self.canvas.sequence;n=self._n()
        if not n:return ''
        base=max(0,min(n-1,base));start=base//60*60;end=min(n,start+60)
        text=seq.seq[start:end];offset=base-start
        dna=escape(text[:offset])+f'<b><span style="background-color:{theme.c("accent")};color:{theme.c("accent_text")}">{escape(text[offset:offset+1])}</span></b>'+escape(text[offset+1:])
        lines=[f'<b>Base {base+1:,}</b> · {start+1:,}–{end:,}',f'<pre>{dna}</pre>']
        if self.canvas._show_features:
            names=[str(feature.label)[:120] for feature in seq.features if feature.visible and any(a<=base<b for a,b in feature_ranges(feature,n))]
            if names:lines.append('<b>Features:</b> '+escape(', '.join(names[:4]))+(f' (+{len(names)-4} more)' if len(names)>4 else ''))
        if self.canvas._show_primers:
            names=[str(primer.name)[:120] for primer in seq.primers if primer.is_bound and primer.visible and any(a<=base<b for a,b in self._intervals(primer.start,primer.end))]
            if names:lines.append('<b>Primers:</b> '+escape(', '.join(names[:4]))+(f' (+{len(names)-4} more)' if len(names)>4 else ''))
        lines.append('Click to jump; drag to browse without changing the selection.')
        return '<qt>'+'<br>'.join(lines)+'</qt>'

    def event(self,event):
        if event.type()==QEvent.ToolTip and self._preview_enabled and self._press_point is None and self._n():
            QToolTip.showText(event.globalPos(),self._preview_text(self._base(event.pos().x())),self)
            event.accept();return True
        return super().event(event)

    def paintEvent(self,event):
        painter=QPainter(self);painter.fillRect(self.rect(),QColor(theme.c('toolbar_bg')))
        seq=self.canvas.sequence
        if seq is None or not len(seq):return
        n=len(seq);painter.setPen(QPen(QColor(theme.c('tick')),1));painter.drawLine(1,15,self.width()-1,15)
        if self.canvas._show_features:
            for feature in seq.features:
                if not feature.visible:continue
                y=7 if feature.strand>0 else 19 if feature.strand<0 else 13
                for start,end in feature.parts or self._intervals(feature.start,feature.end):
                    if 0<=start<end<=n:painter.fillRect(QRectF(self._x(start),y,max(2,self._x(end)-self._x(start)),5),QColor(feature.color or theme.c('text_dim')))
        if self.canvas._show_primers:
            for primer in seq.primers:
                if not primer.is_bound or not getattr(primer,'visible',True):continue
                color=getattr(primer,'color',None) or theme.c('primer_fwd' if primer.strand>=0 else 'primer_rev')
                painter.setPen(QPen(QColor(color),2));y=3 if primer.strand>=0 else 26
                for start,end in self._intervals(primer.start,primer.end):
                    if 0<=start<end<=n:painter.drawLine(QPointF(self._x(start),y),QPointF(max(self._x(start)+2,self._x(end)),y))
        selection=QColor(theme.c('accent'));selection.setAlpha(170)
        for start,end in self.canvas.selected_ranges():
            if 0<=start<end<=n:painter.fillRect(QRectF(self._x(start),29,max(2,self._x(end)-self._x(start)),3),selection)
        painter.setPen(QPen(QColor(theme.c('accent')),1));caret=self._x(min(n,max(0,self.canvas.caret())))
        painter.drawLine(QPointF(caret,5),QPointF(caret,25))
        painter.setPen(QPen(QColor(theme.c('accent')),2));painter.setBrush(Qt.NoBrush)
        painter.drawRoundedRect(self._viewport_rect(),2,2)
        if self.hasFocus():
            painter.setPen(QPen(QColor(theme.c('text_dim')),1,Qt.DotLine));painter.drawRect(self.rect().adjusted(1,1,-2,-2))

    def mousePressEvent(self,event):
        if event.button()!=Qt.LeftButton or not self._n():super().mousePressEvent(event);return
        self.setFocus(Qt.MouseFocusReason);self._press_point=QPointF(event.position());self._dragging=False
        QToolTip.hideText()
        self._gesture_source=self.canvas.sequence
        first,last=self._visible_bases();base=self._base(event.position().x())
        self._grab_bases=max(0,min(last-first,base-first)) if self._viewport_rect().contains(event.position()) else (last-first)//2
        event.accept()

    def _pan_to(self,point):
        self.viewport_requested.emit(max(0,self._base(point.x())-self._grab_bases))

    def mouseMoveEvent(self,event):
        if self._press_point is not None and self._gesture_source is not self.canvas.sequence:
            self._press_point=None;self._dragging=False;self._gesture_source=None;event.ignore();return
        if self._press_point is not None:
            if (event.position()-self._press_point).manhattanLength()>3:self._dragging=True
            if self._dragging:self._pan_to(event.position())
            event.accept();return
        if self._n():
            first,last=self._visible_bases()
            self.setToolTip(f'Base {self._base(event.position().x())+1:,} · visible {first+1:,}–{last:,}. Click to jump; drag to browse while retaining selection.')
        super().mouseMoveEvent(event)

    def mouseReleaseEvent(self,event):
        if event.button()!=Qt.LeftButton or self._press_point is None:super().mouseReleaseEvent(event);return
        if self._gesture_source is not self.canvas.sequence:
            self._press_point=None;self._dragging=False;self._gesture_source=None;event.ignore();return
        if self._dragging or (event.position()-self._press_point).manhattanLength()>3:self._pan_to(event.position())
        else:self.position_clicked.emit(self._base(event.position().x()))
        self._press_point=None;self._dragging=False;self._gesture_source=None;event.accept()

    def keyPressEvent(self,event):
        if self._n() and event.modifiers() in (Qt.NoModifier,Qt.KeypadModifier):
            first,last=self._visible_bases();page=max(self.canvas._bases_per_line,last-first);step=max(self.canvas._bases_per_line,page//4)
            targets={Qt.Key_Left:first-step,Qt.Key_Up:first-step,Qt.Key_Right:first+step,Qt.Key_Down:first+step,
                     Qt.Key_PageUp:first-page,Qt.Key_PageDown:first+page,Qt.Key_Home:0,Qt.Key_End:self._n()-1}
            if event.key() in targets:self.viewport_requested.emit(max(0,min(self._n()-1,targets[event.key()])));event.accept();return
        super().keyPressEvent(event)
