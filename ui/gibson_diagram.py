"""Interactive summary of the actual prepared components, not decorative DNA."""
from PySide6.QtCore import Qt,QRectF,Signal
from PySide6.QtGui import QPainter,QColor,QPen,QPolygonF
from PySide6.QtCore import QPointF
from PySide6.QtWidgets import QWidget
import ui.theme as theme

class GibsonAssemblyDiagram(QWidget):
    component_clicked=Signal(int)
    def __init__(self,parent=None):
        super().__init__(parent);self.plan=None;self._hits=[];self.setMinimumHeight(125)
        self.setAccessibleName('Gibson preparation and assembly diagram')
        self.setToolTip('Click a component to inspect its actual prepared DNA, including PCR tails.')
        theme.subscribe(self.update)
    def set_plan(self,plan):
        self.plan=plan;self.setMinimumWidth(260*len(plan.components) if plan else 240)
        self.setAccessibleDescription(plan.report()[:4000] if plan else 'Choose overlapping PCR primers to simulate the preparation and assembly.');self.update()
    def paintEvent(self,event):
        painter=QPainter(self);painter.setRenderHint(QPainter.Antialiasing);painter.setFont(theme.ui_font(9));painter.setPen(QColor(theme.c('text')));self._hits=[]
        if self.plan is None:painter.drawText(self.rect(),Qt.AlignCenter,'Prepared fragments and overlaps appear after simulation.');return
        count=len(self.plan.components);width=self.width()/count
        for i,(component,step) in enumerate(zip(self.plan.components,self.plan.preparation_steps)):
            x=i*width+12;box=QRectF(x,8,width-24,78);self._hits.append(box)
            color=QColor(theme.c('backbone') if component.vector else ('#df4b4b','#3686d9')[sum(not c.vector for c in self.plan.components[:i])%2])
            painter.setPen(QPen(color,1));painter.setBrush(QColor(theme.c('surface')));painter.drawRoundedRect(box,5,5)
            painter.setPen(QColor(theme.c('text')));name=painter.fontMetrics().elidedText(component.source.name,Qt.ElideRight,int(box.width()-16))
            painter.drawText(box.adjusted(8,3,-8,-45),Qt.AlignCenter,name)
            unit='nt' if getattr(component,'strandedness','double')=='single' else 'bp'
            preparation=f'{step["kind"]} · {len(step["sequence"]):,} {unit}'
            painter.drawText(box.adjusted(8,25,-8,-20),Qt.AlignCenter,painter.fontMetrics().elidedText(preparation,Qt.ElideRight,int(box.width()-16)))
            painter.setPen(QPen(color,3));painter.drawLine(QPointF(x+14,box.bottom()-12),QPointF(box.right()-15,box.bottom()-12))
            painter.setBrush(color);painter.drawPolygon(QPolygonF([QPointF(box.right()-11,box.bottom()-12),QPointF(box.right()-20,box.bottom()-17),QPointF(box.right()-20,box.bottom()-7)]))
            if i<len(self.plan.junctions):
                if hasattr(self.plan,'junction_labels'):label=self.plan.junction_labels[i]
                else:
                    shared=self.plan.junctions[i][2];tm=self.plan.overlap_temperatures[i]
                    label=f'{len(shared)} bp · {tm:.1f} °C'+(' · closure' if i==count-1 else ' →')
                painter.setPen(QColor(theme.c('text')))
                painter.drawText(QRectF(x,92,width-24,25),Qt.AlignCenter,label)
    def mousePressEvent(self,event):
        for i,rect in enumerate(self._hits):
            if rect.contains(event.position()):self.component_clicked.emit(i);event.accept();return
        super().mousePressEvent(event)
