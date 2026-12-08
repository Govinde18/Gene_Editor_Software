"""Keep scrolling a form from silently changing unfocused choices or values."""
from PySide6.QtCore import QObject,QEvent,Qt,QPointF
from PySide6.QtGui import QWheelEvent
from PySide6.QtWidgets import QComboBox,QAbstractSpinBox,QAbstractScrollArea,QApplication


class _WheelGuard(QObject):
    def eventFilter(self,watched,event):
        if event.type()==QEvent.Wheel and not watched.hasFocus():
            parent=watched.parentWidget()
            while parent is not None:
                if isinstance(parent,QAbstractScrollArea):
                    viewport=parent.viewport()
                    forwarded=QWheelEvent(QPointF(viewport.mapFromGlobal(event.globalPosition().toPoint())),event.globalPosition(),event.pixelDelta(),event.angleDelta(),event.buttons(),event.modifiers(),event.phase(),event.inverted(),event.source(),event.pointingDevice())
                    QApplication.sendEvent(viewport,forwarded)
                    if forwarded.isAccepted():event.accept();return True
                parent=parent.parentWidget()
            event.ignore()
            return True
        return super().eventFilter(watched,event)


def protect_form_wheels(root):
    """Preserve click/keyboard editing and focused wheel use on existing controls.

    Ignored wheel events continue to the parent scroll area. Each guard belongs
    to its control, so it survives reparenting and dies with the widget.
    """
    for control in [root]+root.findChildren(QComboBox)+root.findChildren(QAbstractSpinBox):
        if not isinstance(control,(QComboBox,QAbstractSpinBox)) or hasattr(control,'_gge_wheel_guard'):continue
        control.setFocusPolicy(Qt.StrongFocus)
        guard=_WheelGuard(control);control.installEventFilter(guard)
        control._gge_wheel_guard=guard
