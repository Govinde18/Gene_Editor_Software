"""Compact primer table display: added tail and binding segment stay distinct."""
from PySide6.QtCore import Qt,QPointF
from PySide6.QtGui import QColor,QTextLayout,QTextCharFormat,QFontMetrics,QPalette
from PySide6.QtWidgets import QStyledItemDelegate,QStyleOptionViewItem,QStyle,QApplication
import ui.theme as theme

class PrimerSequenceDelegate(QStyledItemDelegate):
    def paint(self,painter,option,index):
        metadata=index.data(Qt.UserRole)
        if not isinstance(metadata,dict) or 'tail_length' not in metadata:
            return super().paint(painter,option,index)
        opt=QStyleOptionViewItem(option);self.initStyleOption(opt,index);text=opt.text;opt.text=''
        style=opt.widget.style() if opt.widget is not None else QApplication.style()
        style.drawControl(QStyle.CE_ItemViewItem,opt,painter,opt.widget)
        font=theme.mono_font(9);metrics=QFontMetrics(font)
        shown=metrics.elidedText(text,Qt.ElideRight,max(0,opt.rect.width()-8));tail=min(max(0,int(metadata['tail_length'])),len(shown))
        selected=bool(opt.state&QStyle.State_Selected)
        group=QPalette.Active if opt.state&QStyle.State_Active else QPalette.Inactive
        selection_text=opt.palette.color(group,QPalette.HighlightedText)
        selection_tail='#9b5700' if selection_text.lightness()<128 else '#ffe0a3'
        layout=QTextLayout(shown,font);formats=[]
        for start,length,color in [(0,tail,selection_tail if selected else '#d37724'),(tail,len(shown)-tail,selection_text.name() if selected else theme.c('text'))]:
            part=QTextLayout.FormatRange();part.start=start;part.length=length;part.format=QTextCharFormat();part.format.setForeground(QColor(color));formats.append(part)
        layout.setFormats(formats);layout.beginLayout();line=layout.createLine()
        if line.isValid():line.setLineWidth(max(0,opt.rect.width()-8))
        layout.endLayout();painter.save();painter.setClipRect(opt.rect)
        layout.draw(painter,QPointF(opt.rect.x()+4,opt.rect.y()+max(0,(opt.rect.height()-metrics.height())/2)))
        painter.restore()
