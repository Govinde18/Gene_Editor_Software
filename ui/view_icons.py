"""Original, resolution-independent line icons for the shared desktop UI."""
import weakref
from PySide6.QtGui import QPixmap,QPainter,QPen,QColor,QIcon,QIconEngine,QPolygonF,QPainterPath
from PySide6.QtCore import Qt,QPointF,QRect,QRectF,QObject,QSize
import ui.theme as theme


class _GlyphEngine(QIconEngine):
    def __init__(self,kind,colors):
        super().__init__();self.kind=kind;self.colors=colors

    def clone(self):return _GlyphEngine(self.kind,self.colors)
    def key(self):return 'GovindeLineIcon:'+self.kind+':'+self.colors[0]

    def paint(self,painter,rect,mode,state):
        if rect.width()<=0 or rect.height()<=0:return
        painter.save()
        try:
            painter.setRenderHint(QPainter.Antialiasing)
            side=min(rect.width(),rect.height())
            painter.translate(rect.x()+(rect.width()-side)/2,rect.y()+(rect.height()-side)/2)
            painter.scale(side/24,side/24)
            color=self.colors[1] if mode==QIcon.Disabled else self.colors[2] if mode==QIcon.Selected or state==QIcon.On else self.colors[0]
            if self.kind in ('eye','eye_off') and mode!=QIcon.Disabled:color=self.colors[0]
            painter.setPen(QPen(QColor(color),1.35,Qt.SolidLine,Qt.RoundCap,Qt.RoundJoin));painter.setBrush(Qt.NoBrush)
            _draw(painter,self.kind,color if mode==QIcon.Disabled or mode==QIcon.Selected else None)
        finally:painter.restore()

    def pixmap(self,size,mode,state):return self.scaledPixmap(size,mode,state,1.0)

    def scaledPixmap(self,size,mode,state,scale):
        image=QPixmap(max(1,size.width()),max(1,size.height()))
        image.setDevicePixelRatio(scale);image.fill(Qt.transparent)
        painter=QPainter(image);self.paint(painter,QRectF(0,0,size.width()/scale,size.height()/scale),mode,state);painter.end()
        return image


def _draw(p,k,force_color=None):
    if k=='wrap_lines':
        p.drawLine(3,5,21,5);p.drawLine(3,11,17,11)
        path=QPainterPath(QPointF(17,11));path.cubicTo(23,11,23,18,17,18);path.lineTo(10,18);p.drawPath(path)
        p.drawPolyline(QPolygonF([QPointF(13,15),QPointF(10,18),QPointF(13,21)]))
    elif k=='fixed_lines':
        p.drawLine(4,3,4,21);p.drawLine(20,3,20,21)
        for y in (6,12,18):p.drawLine(7,y,17,y)
    elif k=='save':
        p.drawRoundedRect(QRectF(4,3,16,18),1,1);p.drawRect(QRectF(7,3,9,6));p.drawRect(QRectF(7,14,10,7));p.drawLine(14,4,14,7)
    elif k in ('undo','redo'):
        if k=='redo':p.translate(24,0);p.scale(-1,1)
        p.drawPolyline(QPolygonF([QPointF(8,4),QPointF(3,9),QPointF(8,14)]))
        path=QPainterPath(QPointF(3,9));path.cubicTo(20,4,24,20,9,20);p.drawPath(path)
    elif k=='copy':
        p.drawRoundedRect(QRectF(3,3,12,15),1,1);p.drawRoundedRect(QRectF(8,7,13,15),1,1)
    elif k=='paste':
        p.drawRoundedRect(QRectF(5,5,15,17),1,1);p.drawRoundedRect(QRectF(9,2,7,5),1,1)
    elif k=='print':
        p.drawRoundedRect(QRectF(3,8,18,10),1,1);p.drawRect(QRectF(6,2,12,7));p.drawRect(QRectF(6,14,12,8));p.drawPoint(18,11)
    elif k=='cut':
        p.drawEllipse(QRectF(3,15,5,5));p.drawEllipse(QRectF(15,15,5,5));p.drawLine(6,17,19,3);p.drawLine(17,17,4,3)
    elif k=='edit':
        p.drawPolyline(QPolygonF([QPointF(4,21),QPointF(6,15),QPointF(17,3),QPointF(21,7),QPointF(10,19),QPointF(4,21)]));p.drawLine(15,5,19,9)
    elif k in ('features','primers'):
        p.drawPolygon(QPolygonF([QPointF(3,7),QPointF(15,7),QPointF(21,12),QPointF(15,17),QPointF(3,17)]))
        if k=='primers':p.drawLine(3,21,20,21)
    elif k=='enzymes':
        p.drawPolyline(QPolygonF([QPointF(5,3),QPointF(5,10),QPointF(18,10),QPointF(18,21)]));p.drawPolyline(QPolygonF([QPointF(3,14),QPointF(14,14),QPointF(14,20)]))
    elif k=='translations':p.setFont(theme.ui_font(9));p.drawText(QRect(0,0,24,24),Qt.AlignCenter,'Aa')
    elif k=='colors':
        for row,color in enumerate(('#62b77c','#69a2df','#dcb968')):
            p.setPen(QPen(QColor(force_color or color),2.5,Qt.SolidLine,Qt.RoundCap));p.drawLine(4,6+row*6,20,6+row*6)
    elif k=='alignments':
        for row in range(4):p.drawLine(3,4+row*5,11,4+row*5);p.drawLine(15,4+row*5,21,4+row*5)
    elif k in ('split_top_bottom','split_side_by_side'):
        p.drawRoundedRect(QRectF(3,3,18,18),1.5,1.5)
        if k=='split_top_bottom':p.drawLine(3,12,21,12)
        else:p.drawLine(12,3,12,21)
    elif k=='minimap':p.drawRect(QRectF(2,7,20,10));p.drawRect(QRectF(7,5,6,14))
    elif k in ('eye','eye_off'):
        path=QPainterPath(QPointF(2,12));path.cubicTo(7,3,17,3,22,12);path.cubicTo(17,21,7,21,2,12)
        p.drawPath(path);p.drawEllipse(QRectF(9,9,6,6))
        if k=='eye_off':p.drawLine(3,21,21,3)
    elif k=='search':p.drawEllipse(QRectF(3,3,12,12));p.drawLine(14,14,21,21)
    elif k=='map':p.drawEllipse(QRectF(4,4,16,16));p.drawLine(12,1,12,7);p.drawLine(17,17,21,21)
    elif k in ('rotate_left','rotate_right','reset'):
        if k=='rotate_right':p.translate(24,0);p.scale(-1,1)
        p.drawArc(QRectF(4,4,16,16),45*16,-280*16)
        p.drawPolyline(QPolygonF([QPointF(14,3),QPointF(18,4),QPointF(17,8)]))
    elif k=='theme':
        p.drawEllipse(QRectF(4,4,16,16));path=QPainterPath();path.moveTo(12,4);path.arcTo(QRectF(4,4,16,16),90,180);path.closeSubpath();p.fillPath(path,p.pen().color())
    elif k=='delete':p.drawRect(QRectF(6,7,12,14));p.drawLine(4,5,20,5);p.drawLine(9,2,15,2);p.drawLine(10,10,10,18);p.drawLine(14,10,14,18)
    elif k=='add':p.drawLine(4,12,20,12);p.drawLine(12,4,12,20)
    elif k in ('import','export'):
        p.drawPolyline(QPolygonF([QPointF(4,15),QPointF(4,21),QPointF(20,21),QPointF(20,15)]))
        if k=='export':p.translate(0,18);p.scale(1,-1)
        p.drawLine(12,2,12,15);p.drawPolyline(QPolygonF([QPointF(7,10),QPointF(12,15),QPointF(17,10)]))
    elif k in ('zoom_in','zoom_out'):
        p.drawEllipse(QRectF(2,2,14,14));p.drawLine(15,15,22,22);p.drawLine(5,9,13,9)
        if k=='zoom_in':p.drawLine(9,5,9,13)
    else:p.drawLine(4,8,20,8);p.drawLine(4,16,20,16)


_cache={}
def view_icon(kind,neutral_checked=False):
    colors=(theme.c('text'),theme.c('text_dim'),theme.c('accent' if neutral_checked else 'accent_text'))
    key=(kind,colors)
    if key not in _cache:_cache[key]=QIcon(_GlyphEngine(kind,colors))
    return _cache[key]


class _IconBinding(QObject):
    def __init__(self,target,kind):
        super().__init__(target);self.target=weakref.ref(target);self.kind=kind
        theme.subscribe(self.refresh);self.refresh()

    def refresh(self):
        target=self.target()
        if target is not None:target.setIcon(view_icon(self.kind,bool(target.property('neutralCheckedIcon'))))


def bind_button(button,kind):
    """Theme-aware button artwork without keeping a closed panel alive."""
    button._gge_icon_binding=_IconBinding(button,kind)
    button.setIconSize(QSize(16,16))
    if hasattr(button,'setToolButtonStyle'):button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
