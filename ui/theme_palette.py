"""Palette changes keep one stable stylesheet and avoid global style reparsing."""
from contextlib import contextmanager
import shiboken6
from PySide6.QtGui import QPalette,QColor
from PySide6.QtWidgets import QWidget

CSS_ROLES=dict(bg='window',surface='base',surface2='alternate-base',toolbar_bg='button',
               border='mid',text='window-text',text_dim='dark',accent='highlight',accent_text='highlighted-text')
ROLES=dict(bg=QPalette.Window,surface=QPalette.Base,surface2=QPalette.AlternateBase,
           toolbar_bg=QPalette.Button,border=QPalette.Mid,text=QPalette.WindowText,
           text_dim=QPalette.Dark,accent=QPalette.Highlight,accent_text=QPalette.HighlightedText)
GROUPS=(QPalette.Active,QPalette.Inactive,QPalette.Disabled)
EXTRA=(QPalette.Text,QPalette.ButtonText,QPalette.ToolTipBase,QPalette.ToolTipText,
       QPalette.PlaceholderText,QPalette.Link,QPalette.LinkVisited,QPalette.BrightText)

def native_palette(tokens):
    palette=QPalette()
    for key,role in ROLES.items():palette.setColor(role,QColor(tokens[key]))
    for role in (QPalette.Text,QPalette.ButtonText,QPalette.ToolTipText):palette.setColor(role,QColor(tokens['text']))
    for role in (QPalette.Link,QPalette.LinkVisited):palette.setColor(role,QColor(tokens['accent']))
    palette.setColor(QPalette.ToolTipBase,QColor(tokens['surface2']))
    palette.setColor(QPalette.PlaceholderText,QColor(tokens['text_dim']))
    palette.setColor(QPalette.BrightText,QColor(tokens['accent_text']))
    for role in (QPalette.WindowText,QPalette.Text,QPalette.ButtonText):
        palette.setColor(QPalette.Disabled,role,QColor(tokens['text_dim']))
    return palette

def matches(first,second):
    return all(first.color(group,role)==second.color(group,role)
               for group in GROUPS for role in tuple(ROLES.values())+EXTRA)

@contextmanager
def hold_updates(app):
    windows=[(widget,widget.updatesEnabled()) for widget in app.topLevelWidgets()]
    try:
        for widget,enabled in windows:
            if enabled and shiboken6.isValid(widget):widget.setUpdatesEnabled(False)
        yield
    finally:
        for widget,enabled in windows:
            if enabled and shiboken6.isValid(widget):widget.setUpdatesEnabled(True)

def refresh_palette_widgets(app,palette):
    app.setPalette(palette)
    # Qt caches palette(...) brushes in stylesheet render rules. A local polish
    # invalidates those brushes without rebuilding the application stylesheet.
    for widget in app.allWidgets():
        if not shiboken6.isValid(widget):continue
        widget.style().unpolish(widget)
        if shiboken6.isValid(widget):widget.style().polish(widget);QWidget.update(widget)
