"""Scrollable, literal primer/template duplex display used while editing."""
from PySide6.QtCore import Qt, QRectF, QEvent, Signal
from PySide6.QtGui import QPainter, QColor, QFontMetrics, QKeySequence
from PySide6.QtWidgets import QAbstractScrollArea, QApplication, QToolTip
import ui.theme as theme


class PrimerDuplexView(QAbstractScrollArea):
    selection_changed = Signal(str)
    def __init__(self, parent=None):
        super().__init__(parent)
        self.bases = ()
        self._anchor = self._cursor = -1
        self.setFocusPolicy(Qt.StrongFocus)
        self.viewport().setMouseTracking(True)
        self.setAccessibleName('Primer and template duplex')
        self.setAccessibleDescription('Select primer bases with the mouse or Shift and arrow keys. Control C copies selected primer bases in 5 prime to 3 prime order.')
        self.setMinimumHeight(126)
        self.setMaximumHeight(150)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.horizontalScrollBar().valueChanged.connect(lambda _: self.viewport().update())
        self.setToolTip('Primer reads 5′→3′. Matching bases align with the template; unpaired or mismatched bases are raised. Ambiguous bases have no confirmed bond.')

    def set_bases(self, bases):
        self.bases = tuple(bases)
        self._anchor = self._cursor = -1
        self.horizontalScrollBar().setValue(0)
        self.selection_changed.emit('')
        self._range()
        self.viewport().update()

    def selected_text(self):
        if self._anchor < 0:return ''
        a,b=sorted((self._anchor,self._cursor))
        return ''.join(base.base for base in self.bases[a:b+1])

    def event(self,event):
        if event.type()==QEvent.ShortcutOverride and (event.matches(QKeySequence.Copy) or event.matches(QKeySequence.SelectAll)):
            event.accept();return True
        return super().event(event)

    def _base_at(self, point):
        width=QFontMetrics(theme.mono_font(10)).horizontalAdvance('G')
        index=int((point.x()+self.horizontalScrollBar().value()-46)//width)
        return index if 0<=index<len(self.bases) else -1

    def _select(self, index, extend=False):
        if not self.bases:return
        index=max(0,min(index,len(self.bases)-1))
        if not extend or self._anchor<0:self._anchor=index
        self._cursor=index
        self.selection_changed.emit(self.selected_text())
        width=QFontMetrics(theme.mono_font(10)).horizontalAdvance('G')
        left=46+index*width;bar=self.horizontalScrollBar()
        if left<bar.value():bar.setValue(left)
        elif left+width>bar.value()+self.viewport().width():bar.setValue(left+width-self.viewport().width())
        self.viewport().update()

    def mousePressEvent(self,event):
        if event.button()==Qt.LeftButton:
            index=self._base_at(event.position())
            if index>=0:
                self.setFocus(Qt.MouseFocusReason)
                self._select(index,bool(event.modifiers() & Qt.ShiftModifier));event.accept();return
        super().mousePressEvent(event)

    def mouseMoveEvent(self,event):
        index=self._base_at(event.position())
        if event.buttons() & Qt.LeftButton and self._anchor>=0:
            if index>=0:self._select(index,True)
        elif index>=0:
            base=self.bases[index]
            position=f'Template position {base.position+1:,}' if base.position is not None else 'Unpaired extension'
            QToolTip.showText(event.globalPosition().toPoint(),f'Primer base {index+1}: {base.base} · {base.state}\n{position}',self.viewport())
        else:QToolTip.hideText()
        super().mouseMoveEvent(event)

    def keyPressEvent(self,event):
        if event.matches(QKeySequence.Copy):
            if self.selected_text():QApplication.clipboard().setText(self.selected_text())
            event.accept();return
        if event.matches(QKeySequence.SelectAll):
            if self.bases:self._anchor=0;self._select(len(self.bases)-1,True)
            event.accept();return
        key=event.key()
        if key in (Qt.Key_Left,Qt.Key_Right,Qt.Key_Home,Qt.Key_End):
            index=(0 if self._cursor<0 else self._cursor+(1 if key==Qt.Key_Right else -1))
            if key==Qt.Key_Home:index=0
            elif key==Qt.Key_End:index=len(self.bases)-1
            self._select(index,bool(event.modifiers() & Qt.ShiftModifier));event.accept();return
        if key==Qt.Key_Escape:
            self._anchor=self._cursor=-1;self.selection_changed.emit('');self.viewport().update();event.accept();return
        super().keyPressEvent(event)

    def _range(self):
        width = QFontMetrics(theme.mono_font(10)).horizontalAdvance('G')
        self.horizontalScrollBar().setRange(0, max(0, 100 + width * len(self.bases) - self.viewport().width()))
        self.horizontalScrollBar().setPageStep(self.viewport().width())

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._range()

    def paintEvent(self, event):
        p = QPainter(self.viewport())
        p.fillRect(self.viewport().rect(), QColor(theme.c('surface')))
        p.setFont(theme.mono_font(10))
        fm = QFontMetrics(p.font()); cw = fm.horizontalAdvance('G'); h = fm.height()
        x0 = 46 - self.horizontalScrollBar().value()
        p.setPen(QColor(theme.c('text_dim')))
        if not self.bases:
            p.drawText(self.viewport().rect(), Qt.AlignCenter, 'No duplex to display')
            return
        p.drawText(x0 - 30, 2 * h + 6, '5′')
        p.drawText(x0 - 30, 4 * h + 6, '3′')
        for i, b in enumerate(self.bases):
            x = x0 + i * cw
            if x + cw < 0 or x > self.viewport().width():continue
            if self._anchor>=0 and min(self._anchor,self._cursor)<=i<=max(self._anchor,self._cursor):
                p.fillRect(QRectF(x,4,cw,4*h+6),QColor(theme.c('selection')))
            color = theme.c('success' if b.state == 'match' else 'warning' if b.state == 'ambiguous' else 'danger')
            p.setPen(QColor(color))
            p.drawText(QRectF(x, h + 6 if b.state == 'match' else 6, cw, h), Qt.AlignCenter, b.base)
            p.setPen(QColor(theme.c('text_dim')))
            if b.state == 'match':p.drawText(QRectF(x, 2 * h + 6, cw, h), Qt.AlignCenter, '|')
            if b.template:p.drawText(QRectF(x, 3 * h + 6, cw, h), Qt.AlignCenter, b.template)
        p.drawText(x0 + len(self.bases) * cw + 6, 2 * h + 6, '3′')
        p.drawText(x0 + len(self.bases) * cw + 6, 4 * h + 6, '5′')
