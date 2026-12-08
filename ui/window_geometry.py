"""Keep initial/restored editor controls inside an available desktop work area."""
import weakref
from PySide6.QtCore import QRect,QObject,QEvent
from PySide6.QtWidgets import QApplication,QDialog,QMainWindow,QFileDialog


def bounded_geometry(current,available,minimum):
    # Reserve room for the native Windows title bar, borders and a small margin.
    width=max(minimum.width(),min(current.width(),max(1,available.width()-16)))
    height=max(minimum.height(),min(current.height(),max(1,available.height()-48)))
    left=max(available.left()+8,min(current.left(),available.right()-width-7))
    top=max(available.top()+32,min(current.top(),available.bottom()-height-7))
    return QRect(left,top,width,height)


def fit_to_screen(window):
    if window.isMaximized() or window.isFullScreen():return
    screens=QApplication.screens()
    if not screens:return
    current=window.geometry()
    screen=max(screens,key=lambda screen:screen.availableGeometry().intersected(current).width()*screen.availableGeometry().intersected(current).height())
    if not screen.availableGeometry().intersects(current):screen=QApplication.primaryScreen() or screen
    window.setGeometry(bounded_geometry(current,screen.availableGeometry(),window.minimumSize()))


class _OwnedWindowBounds(QObject):
    def __init__(self,owner):super().__init__(owner);self.owner=weakref.ref(owner)

    def eventFilter(self,widget,event):
        if event.type()==QEvent.Show and isinstance(widget,(QDialog,QMainWindow)) and not isinstance(widget,QFileDialog):
            owner=self.owner()
            # QWidget.isAncestorOf stops at top-level window boundaries, while
            # editor dialogs/documents deliberately remain separate windows.
            parent=widget.parentWidget()
            while parent is not None and parent is not owner:parent=parent.parentWidget()
            if owner is not None and widget is not owner and parent is owner and not widget.property('_gge_screen_fitted'):
                widget.setProperty('_gge_screen_fitted',True)
                fit_to_screen(widget)
        return False


def install_owned_window_bounds(owner):
    """Bound only this editor's first-shown dialogs/documents; leave user resizing alone."""
    if getattr(owner,'_owned_window_bounds',None) is None:
        owner._owned_window_bounds=_OwnedWindowBounds(owner)
        QApplication.instance().installEventFilter(owner._owned_window_bounds)
