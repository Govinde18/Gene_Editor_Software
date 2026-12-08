"""Nucleotide lettering controls shared by document and cloning sequence views."""
from PySide6.QtGui import QActionGroup
from PySide6.QtCore import Qt

SIZES=(8,9,10,11,12,14,16,18,20,24)
NAMED_SIZES=(('Biggest',18),('Bigger',16),('Big',14),('Normal',12),('Small',10),('Smaller',9),('Smallest',8))


def font_key(event):
    mods=event.modifiers();key=event.key()
    if mods not in (Qt.ControlModifier,Qt.ControlModifier|Qt.ShiftModifier):return None
    if key in (Qt.Key_Plus,Qt.Key_Equal):return 1
    if mods==Qt.ControlModifier and key==Qt.Key_Minus:return -1
    if mods==Qt.ControlModifier and key==Qt.Key_0:return 0
    return None


def fill_menu(menu, canvas_getter):
    menu.clear()
    canvas=canvas_getter()
    if canvas is None:
        menu.addAction('Open a Sequence View').setEnabled(False)
        return
    group=QActionGroup(menu);group.setExclusive(True)
    # Replacing the menu must also release the old action group.
    old=getattr(menu,'_font_group',None)
    if old is not None:old.deleteLater()
    menu._font_group=group
    current=canvas._font.pointSize()
    for label,size in NAMED_SIZES:
        normal=getattr(menu,'_normal_action',None) if label=='Normal' else None
        action=normal or menu.addAction(label)
        if normal is not None:menu.addAction(normal)
        action.setToolTip(f'Nucleotide lettering: {size} pt')
        action.setCheckable(True);action.setChecked(size==current);group.addAction(action)
        if normal is None:action.triggered.connect(lambda checked=False,size=size:canvas.set_font_size(size))
    exact=menu.addMenu('Exact Size')
    for size in SIZES:
        action=exact.addAction(f'{size} pt');action.setCheckable(True);action.setChecked(size==current)
        action.triggered.connect(lambda checked=False,size=size:canvas.set_font_size(size))
    menu.addSeparator()
    for label,step in [('Increase',1),('Decrease',-1)]:
        action=menu.addAction(label)
        action.setEnabled(current<24 if step>0 else current>8)
        action.triggered.connect(lambda checked=False,step=step:resize(canvas,step))


def resize(canvas,step):
    size=canvas._font.pointSize()
    choices=[value for value in SIZES if value>size] if step>0 else [value for value in SIZES if value<size]
    if choices:canvas.set_font_size(min(choices) if step>0 else max(choices))


def active_view(window):
    """Return the visible sequence/map target; never zoom an unrelated hidden map."""
    from PySide6.QtWidgets import QApplication
    from ui.sequence_viewer import _SeqCanvas
    from ui.map_widget import MapCanvas
    from ui.keyboard_shortcuts import focused_context
    focus=QApplication.focusWidget()
    while focus is not None and focus is not window:
        if isinstance(focus,(_SeqCanvas,MapCanvas)) and focus.isVisible():return focus
        focus=focus.parentWidget()
    preview=focused_context(window,'preview')
    if preview is not None:
        if preview.views.currentIndex()==0:return preview.map
        if preview.views.currentIndex()==1 and preview.viewer is not None:return preview.viewer.canvas()
        return None
    tab=window.current_tab()
    if tab.nav_index()==1:return tab.seq_viewer.canvas()
    if tab.nav_index()==0:return tab.map.canvas
    return None


def zoom_active(window,step):
    from ui.sequence_viewer import _SeqCanvas
    target=active_view(window)
    if isinstance(target,_SeqCanvas):resize(target,step)
    elif target is not None:target.zoom(1.15 if step>0 else 1/1.15)


def active_sequence(window):
    from ui.sequence_viewer import _SeqCanvas
    target=active_view(window)
    return target if isinstance(target,_SeqCanvas) else None


def reset_active(window):
    canvas=active_sequence(window)
    if canvas is not None:canvas.set_font_size(12)
