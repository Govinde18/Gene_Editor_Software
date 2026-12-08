"""Inline feature disclosure with lazy read-only detail widgets."""
import weakref
from pathlib import Path
import shiboken6
from PySide6.QtCore import Qt,Signal,QSize,QTimer
from PySide6.QtGui import QTextOption,QColor,QTextCursor
from PySide6.QtWidgets import QTreeWidgetItem,QTextBrowser,QFrame,QGraphicsOpacityEffect,QAbstractItemView
from ui.primer_record_tree import PrimerRecordTree


class FeatureRecordTree(PrimerRecordTree):
    details_requested=Signal(int)
    visibility_requested=Signal(int)

    def __init__(self,parent=None):
        super().__init__(7,parent)
        self.setObjectName('featureRecordTree')
        from ui import theme
        theme.subscribe(self._apply_appearance);self._apply_appearance()
        self.setHeaderLabels(['Feature','Location','Size','Color','Direction','Type',''])
        self.setAccessibleName('Features with expandable details')
        self.setAccessibleDescription('Checkboxes select features for actions. The final eye column shows or hides a feature. Press Space in the eye column to toggle visibility. Expand a feature for details.')
        self.cellClicked.connect(lambda row,column:self.visibility_requested.emit(row) if column==6 else None)
        self.itemExpanded.connect(self._expanded)
        self.itemCollapsed.connect(self._collapsed)
        self._pending_bodies=[]
        self._reveal_timer=QTimer(self);self._reveal_timer.setInterval(16);self._reveal_timer.timeout.connect(self._reveal_details)

    def _apply_appearance(self):
        from ui import theme
        base=Path(__file__).resolve().parents[1]/'assets/ui';palette='dark' if theme.is_dark() else 'light'
        closed=(base/f'feature-chevron-closed-{palette}.svg').as_posix()
        opened=(base/f'feature-chevron-open-{palette}.svg').as_posix()
        self.setStyleSheet(f'QTreeWidget#featureRecordTree::branch:has-children:closed {{ image: url("{closed}"); }} QTreeWidget#featureRecordTree::branch:has-children:open {{ image: url("{opened}"); }}')
        from ui.view_icons import view_icon
        self._eye_icons={visible:view_icon('eye' if visible else 'eye_off') for visible in (False,True)}

    def set_feature_visible(self,row,visible):
        from ui import theme
        item=self.topLevelItem(row)
        if item is None:return
        item.setIcon(6,self._eye_icons[bool(visible)])
        item.setToolTip(6,'Hide feature on map and sequence' if visible else 'Show feature on map and sequence')
        item.setData(6,Qt.AccessibleTextRole,'Shown' if visible else 'Hidden')
        for column in range(6):item.setForeground(column,QColor(theme.c('text') if visible else theme.c('text_dim')))

    def keyPressEvent(self,event):
        if self.currentColumn()==6 and event.key() in (Qt.Key_Space,Qt.Key_Return,Qt.Key_Enter):
            self.visibility_requested.emit(self.currentRow());event.accept();return
        super().keyPressEvent(event)

    def add_detail_placeholder(self,row):
        child=QTreeWidgetItem(self.topLevelItem(row),[''])
        child.setFlags(Qt.ItemIsEnabled);child.setFirstColumnSpanned(True)
        child.setSizeHint(0,QSize(0,1))

    def _expanded(self,item):
        if item.parent() is None:self.details_requested.emit(self.indexOfTopLevelItem(item))

    def _collapsed(self,item):
        if item.parent() is None and item.childCount():
            body=self.itemWidget(item.child(0),0)
            if body is not None:body.setProperty('detailsExpanded',False);self._set_body_opacity(body,0)

    def _set_body_opacity(self,body,value):
        effect=body.graphicsEffect()
        if effect is None:effect=QGraphicsOpacityEffect(body);body.setGraphicsEffect(effect)
        effect.setOpacity(value);body.setAttribute(Qt.WA_TransparentForMouseEvents,value==0)

    def _queue_reveal(self,body):
        if not self.isAnimated() and self.state()!=QAbstractItemView.AnimatingState:
            self._set_body_opacity(body,1);return
        self._set_body_opacity(body,0);body.setProperty('settledFrames',0)
        if not any(ref() is body for ref in self._pending_bodies):self._pending_bodies.append(weakref.ref(body))
        self._reveal_timer.start()

    def _reveal_details(self):
        pending=[]
        for ref in self._pending_bodies:
            body=ref()
            if body is None or not shiboken6.isValid(body):continue
            if not body.property('detailsExpanded'):continue
            if self.state()==QAbstractItemView.AnimatingState:
                body.setProperty('settledFrames',0);pending.append(ref);continue
            frames=int(body.property('settledFrames') or 0)+1;body.setProperty('settledFrames',frames)
            if frames<2:pending.append(ref)
            else:self._set_body_opacity(body,1)
        self._pending_bodies=pending
        if not pending:self._reveal_timer.stop()

    def show_details(self,row,html):
        parent=self.topLevelItem(row)
        if parent is None or not parent.childCount():return
        child=parent.child(0);body=self.itemWidget(child,0)
        if body is None:
            body=QTextBrowser(self);body.setReadOnly(True);body.setFrameShape(QFrame.NoFrame)
            body.setOpenLinks(False);body.setOpenExternalLinks(False)
            body.setStyleSheet('QTextBrowser { background: transparent; border: none; }')
            body.setWordWrapMode(QTextOption.WrapAnywhere)
            self.setItemWidget(child,0,body)
        already_visible=bool(body.property('detailsExpanded')) and body.graphicsEffect() is not None and body.graphicsEffect().opacity()>.99
        body.setProperty('detailsExpanded',parent.isExpanded())
        saved_scroll=None
        if body.property('summaryHtml')!=html:
            previous=body.toPlainText();cursor=body.textCursor();anchor,position=cursor.anchor(),cursor.position()
            scroll=(body.horizontalScrollBar().value(),body.verticalScrollBar().value())
            body.setHtml(html);body.setProperty('summaryHtml',html)
            if body.toPlainText()==previous:
                limit=max(0,body.document().characterCount()-1)
                cursor=body.textCursor();cursor.setPosition(min(anchor,limit));cursor.setPosition(min(position,limit),QTextCursor.KeepAnchor)
                body.setTextCursor(cursor);saved_scroll=scroll
        self._size_detail(child,body)
        if saved_scroll is not None:
            body.horizontalScrollBar().setValue(saved_scroll[0]);body.verticalScrollBar().setValue(saved_scroll[1])
        if parent.isExpanded() and not already_visible:self._queue_reveal(body)

    def _size_detail(self,child,body):
        body.document().setTextWidth(max(160,self.viewport().width()-54))
        height=max(90,min(260,int(body.document().size().height())+18))
        body.setFixedHeight(height);child.setSizeHint(0,QSize(0,height))

    def resizeEvent(self,event):
        super().resizeEvent(event)
        for row in range(self.topLevelItemCount()):
            item=self.topLevelItem(row)
            if item.childCount():
                child=item.child(0);body=self.itemWidget(child,0)
                if body is not None:self._size_detail(child,body)
