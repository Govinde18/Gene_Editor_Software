"""Application theme: dark / light palettes, stylesheet generation, fonts.

Usage
-----
    import ui.theme as theme
    theme.c("text")          # colour hex string for the active theme
    theme.is_dark()
    theme.toggle()           # switches theme and re-applies the stylesheet
    theme.mono_font(11)      # platform-appropriate monospace QFont
    theme.subscribe(cb)      # cb() is called after every theme change

The palette is intentionally minimal: white-on-dark or black-on-light with a
single accent colour used only for selected / active / focus states.
"""

from __future__ import annotations
import sys
from pathlib import Path
from typing import Callable

from PySide6.QtGui import QFont, QFontDatabase
from PySide6.QtWidgets import QApplication

_DARK = {
    "bg":          "#24262c",
    "surface":     "#191b1f",
    "surface2":    "#2c2f36",
    "toolbar_bg":  "#24272f",
    "border":      "#41454d",
    "text":        "#e8e8e8",
    "text_dim":    "#a5abb5",
    "accent":      "#4c8dff",
    "accent_text": "#ffffff",
    "success":     "#4cd37b",
    "warning":     "#ffb547",
    "danger":      "#ff5f5f",
    "enzyme":      "#dce0e6",
    "primer_fwd":  "#5bc4fa",
    "primer_rev":  "#ff9f43",
    "map_bg":      "#191b1f",
    "backbone":    "#d0d3d8",
    "tick":        "#6b6f76",
    "selection":   "#355d9e",
}

_LIGHT = {
    "bg":          "#f3f4f5",
    "surface":     "#ffffff",
    "surface2":    "#eef0f3",
    "toolbar_bg":  "#f6f7f8",
    "border":      "#d9dce1",
    "text":        "#1c1e21",
    "text_dim":    "#6c727c",
    "accent":      "#1a6fe0",
    "accent_text": "#ffffff",
    "success":     "#1f9d55",
    "warning":     "#c77700",
    "danger":      "#d63b3b",
    "enzyme":      "#30343b",
    "primer_fwd":  "#1565c0",
    "primer_rev":  "#b04000",
    "map_bg":      "#ffffff",
    "backbone":    "#2b2d31",
    "tick":        "#a3a8b0",
    "selection":   "#bcd4ff",
}

_state = {"dark": True}
class _ThemeCallback:
    """Do not keep closed windows alive through their theme callbacks."""
    def __init__(self,cb):
        import weakref
        owner=getattr(cb,"__self__",None)
        self.owner=weakref.ref(owner) if owner is not None else None
        self.name=getattr(cb,"__name__",None)
        self.function=cb if owner is None else None

    def get(self):
        if self.owner is None:return self.function
        owner=self.owner()
        return getattr(owner,self.name,None) if owner is not None else None


_subscribers: list[_ThemeCallback] = []


def is_dark() -> bool:
    return _state["dark"]


def set_dark(dark: bool):
    dark=bool(dark)
    if dark==_state["dark"]:
        app=QApplication.instance()
        from ui.theme_palette import native_palette,matches
        if app is not None and app.styleSheet()==stylesheet() and app.font()==ui_font(9) and matches(app.palette(),native_palette(palette())):return
    _state["dark"] = dark
    apply()


def toggle():
    set_dark(not _state["dark"])


def palette() -> dict:
    return _DARK if _state["dark"] else _LIGHT


def c(key: str) -> str:
    """Return the colour for *key* in the active theme."""
    return palette().get(key, "#ff00ff")


def subscribe(cb: Callable[[], None]):
    if not any(entry.get()==cb for entry in _subscribers):
        _subscribers.append(_ThemeCallback(cb))


def unsubscribe(cb: Callable[[], None]):
    _subscribers[:]=[entry for entry in _subscribers if entry.get() not in (None,cb)]


# ------------------------------------------------------------------ fonts
_MONO_CANDIDATES = ["Consolas", "Cascadia Mono", "Menlo", "SF Mono",
                    "DejaVu Sans Mono", "Liberation Mono", "Courier New"]
_UI_CANDIDATES = ["Segoe UI", "Helvetica Neue", "Inter", "Noto Sans",
                  "DejaVu Sans", "Arial"]
_font_cache: dict[str, str] = {}


def _pick(candidates: list[str], key: str) -> str:
    if key in _font_cache:
        return _font_cache[key]
    fam = candidates[-1]
    try:
        available = set(QFontDatabase.families())
        for name in candidates:
            if name in available:
                fam = name
                break
    except Exception:
        pass
    _font_cache[key] = fam
    return fam


def mono_family() -> str:
    return _pick(_MONO_CANDIDATES, "mono")


def ui_family() -> str:
    return _pick(_UI_CANDIDATES, "ui")


def mono_font(size: int = 11, bold: bool = False) -> QFont:
    f = QFont(mono_family(), size)
    f.setStyleHint(QFont.Monospace)
    f.setBold(bold)
    return f


def ui_font(size: int = 10, bold: bool = False) -> QFont:
    f = QFont(ui_family(), size)
    f.setBold(bold)
    return f


# ------------------------------------------------------------------ stylesheet
def stylesheet() -> str:
    from ui.theme_palette import CSS_ROLES
    p={key:'palette('+role+')' for key,role in CSS_ROLES.items()}
    ui = ui_family()
    close_icon=(Path(__file__).resolve().parents[1]/'assets/ui/close-neutral.svg').as_posix()
    glyph_root=Path(__file__).resolve().parents[1]/'assets/ui'
    check_icon=(glyph_root/'check-white.svg').as_posix();mixed_icon=(glyph_root/'mixed-white.svg').as_posix();radio_icon=(glyph_root/'radio-dot.svg').as_posix()
    spin_up=(glyph_root/'spin-up.svg').as_posix();spin_down=(glyph_root/'spin-down.svg').as_posix()
    return f"""
QMainWindow, QDialog, QWidget {{
    background-color: {p['bg']};
    color: {p['text']};
    font-size: 12px;
    widget-animation-duration: 120;
}}
QToolTip {{
    background: {p['surface2']};
    color: {p['text']};
    border: 1px solid {p['border']};
    padding: 4px 8px;
}}
QMenuBar {{
    background: {p['toolbar_bg']};
    color: {p['text']};
    border-bottom: 1px solid {p['border']};
}}
QMenuBar::item {{ padding: 3px 7px; background: transparent; }}
QMenuBar::item:selected {{ background: {p['accent']}; color: {p['accent_text']}; }}
QMenu {{
    background: {p['surface']};
    color: {p['text']};
    border: 1px solid {p['border']};
    padding: 4px;
}}
QMenu::item {{ padding: 5px 24px 5px 12px; border-radius: 3px; }}
QMenu::item:selected {{ background: {p['accent']}; color: {p['accent_text']}; }}
QMenu::separator {{ height: 1px; background: {p['border']}; margin: 4px 6px; }}
QToolBar {{
    background: {p['toolbar_bg']};
    border-bottom: 1px solid {p['border']};
    spacing: 2px;
    padding: 3px 5px;
}}
QToolBar QToolButton {{
    background: transparent;
    color: {p['text']};
    border: 1px solid transparent;
    border-radius: 3px;
    padding: 3px 7px;
}}
QToolBar QToolButton:hover {{ background: {p['surface2']}; border-color: {p['border']}; }}
QToolBar QToolButton:checked {{ background: {p['accent']}; color: {p['accent_text']}; }}
QToolBar QToolButton:pressed {{ background: {p['surface2']}; }}
QStatusBar {{
    background: {p['toolbar_bg']};
    color: {p['text_dim']};
    border-top: 1px solid {p['border']};
}}
QStatusBar::item {{ border: none; }}
QTabWidget::pane {{
    border: 1px solid {p['border']};
    background: {p['surface']};
    top: -1px;
}}
QTabBar::tab {{
    background: {p['toolbar_bg']};
    color: {p['text_dim']};
    padding: 5px 11px;
    border: none;
    border-bottom: 2px solid transparent;
    border-radius: 0px;
    margin-right: 0px;
}}
QTabBar::tab:selected {{ background: {p['surface']}; color: {p['text']}; border-bottom-color: {p['accent']}; }}
QTabBar::tab:hover {{ color: {p['text']}; }}
QTabBar::close-button {{ subcontrol-position: right; image: url("{close_icon}"); width: 16px; height: 16px; margin-left: 4px; }}
QTabBar::close-button:hover {{ background: {p['surface2']}; border-radius: 2px; }}
QTabWidget[role="workflowTabs"]::pane, QTabWidget[role="previewViews"]::pane {{
    border: 1px solid {p['border']}; background: {p['surface']}; top: -1px;
}}
QTabWidget[role="workflowTabs"] > QTabBar::tab, QTabWidget[role="previewViews"] > QTabBar::tab {{
    background: {p['toolbar_bg']}; padding: 5px 11px; color: {p['text_dim']};
    border: none; border-bottom: 2px solid transparent; border-radius: 0px; margin: 0px;
}}
QTabWidget[role="workflowTabs"] > QTabBar::tab:selected, QTabWidget[role="previewViews"] > QTabBar::tab:selected {{
    color: {p['text']}; border-bottom: 2px solid {p['accent']}; background: {p['surface']};
}}
QGroupBox {{
    border: 1px solid {p['border']};
    border-radius: 5px;
    margin-top: 12px;
    padding: 12px 6px 6px 6px;
    background: {p['surface']};
    color: {p['text']};
    font-weight: 600;
}}
QGroupBox::title {{
    subcontrol-origin: margin;
    left: 10px;
    padding: 0 4px;
    color: {p['text_dim']};
}}
QPushButton {{
    background: {p['surface2']};
    color: {p['text']};
    border: 1px solid {p['border']};
    border-radius: 4px;
    padding: 5px 12px;
    min-height: 18px;
}}
QPushButton:hover {{ border-color: {p['accent']}; }}
QPushButton:pressed {{ background: {p['border']}; }}
QPushButton:disabled {{ color: {p['text_dim']}; }}
QPushButton[primary="true"] {{
    background: {p['accent']};
    color: {p['accent_text']};
    border-color: {p['accent']};
    font-weight: 600;
}}
QPushButton[primary="true"]:hover {{ background: {p['accent']}; }}
QPushButton[primary="true"]:disabled {{
    background: {p['surface2']}; color: {p['text_dim']}; border-color: {p['border']};
}}
QPushButton:checked {{ background: {p['accent']}; color: {p['accent_text']}; }}
QToolButton {{
    background: transparent;
    color: {p['text']};
    border: 1px solid transparent;
    border-radius: 4px;
    padding: 4px 8px;
}}
QToolButton:hover {{ background: {p['surface2']}; border-color: {p['border']}; }}
QToolButton[compactIcon="true"] {{ padding: 3px 4px; }}
QToolButton:checked {{ background: {p['accent']}; color: {p['accent_text']}; }}
QToolButton::menu-indicator {{ image: none; width: 0px; }}
QLineEdit, QTextEdit, QPlainTextEdit, QSpinBox, QDoubleSpinBox, QComboBox {{
    background: {p['surface2']};
    color: {p['text']};
    border: 1px solid {p['border']};
    border-radius: 4px;
    padding: 4px 6px;
    selection-background-color: {p['accent']};
    selection-color: {p['accent_text']};
}}
QLineEdit:focus, QTextEdit:focus, QPlainTextEdit:focus, QSpinBox:focus,
QDoubleSpinBox:focus, QComboBox:focus {{ border: 1px solid {p['accent']}; }}
QComboBox::drop-down {{ border: none; width: 20px; }}
QComboBox::down-arrow {{ image: url("{spin_down}"); width: 8px; height: 5px; }}
QComboBox QAbstractItemView {{
    background: {p['surface']};
    color: {p['text']};
    border: 1px solid {p['border']};
    selection-background-color: {p['accent']};
    selection-color: {p['accent_text']};
}}
QSpinBox::up-button, QSpinBox::down-button,
QDoubleSpinBox::up-button, QDoubleSpinBox::down-button {{
    background: {p['surface']};
    border-left: 1px solid {p['border']};
    width: 16px;
}}
QTableWidget, QTableView, QListWidget, QTreeWidget {{
    background: {p['surface']};
    color: {p['text']};
    gridline-color: {p['border']};
    border: 1px solid {p['border']};
    alternate-background-color: {p['surface2']};
    selection-background-color: {p['accent']};
    selection-color: {p['accent_text']};
    outline: none;
}}
QTableWidget::item, QListWidget::item {{ padding: 3px; }}
QTableWidget::item:selected, QListWidget::item:selected {{
    background: {p['accent']};
    color: {p['accent_text']};
}}
QHeaderView::section {{
    background: {p['surface2']};
    color: {p['text_dim']};
    border: none;
    border-right: 1px solid {p['border']};
    border-bottom: 1px solid {p['border']};
    padding: 4px 6px;
    font-family: "{ui}";
    font-size: 12px;
    font-weight: 500;
}}
QTableCornerButton::section {{ background: {p['surface2']}; border: none; }}
QCheckBox {{ spacing: 6px; color: {p['text']}; }}
QCheckBox::indicator {{
    width: 14px; height: 14px;
    border: 1px solid {p['border']};
    border-radius: 3px;
    background: {p['surface2']};
}}
QCheckBox::indicator:checked {{ background: {p['accent']}; border-color: {p['accent']}; image: url("{check_icon}"); }}
QCheckBox::indicator:indeterminate {{ background: {p['accent']}; border-color: {p['accent']}; image: url("{mixed_icon}"); }}
QCheckBox::indicator:disabled:checked, QCheckBox::indicator:disabled:indeterminate {{ background: {p['text_dim']}; border-color: {p['text_dim']}; }}
QAbstractItemView::indicator {{
    width: 14px; height: 14px;
    border: 1px solid {p['text_dim']};
    border-radius: 3px;
    background: {p['surface2']};
}}
QAbstractItemView::indicator:checked {{ background: {p['accent']}; border-color: {p['accent']}; image: url("{check_icon}"); }}
QAbstractItemView::indicator:indeterminate {{ background: {p['accent']}; border-color: {p['accent']}; image: url("{mixed_icon}"); }}
QAbstractItemView::indicator:disabled {{ border-color: {p['border']}; }}
QRadioButton::indicator {{
    width: 13px; height: 13px;
    border: 1px solid {p['border']};
    border-radius: 7px;
    background: {p['surface2']};
}}
QRadioButton::indicator:checked {{ background: {p['accent']}; border-color: {p['accent']}; image: url("{radio_icon}"); }}
QRadioButton::indicator:disabled:checked {{ background: {p['text_dim']}; border-color: {p['text_dim']}; }}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow {{ image: url("{spin_up}"); width:8px; height:5px; }}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow {{ image: url("{spin_down}"); width:8px; height:5px; }}
QScrollBar:vertical {{
    background: {p['bg']};
    width: 11px;
    margin: 0;
}}
QScrollBar::handle:vertical {{
    background: {p['border']};
    border-radius: 5px;
    min-height: 24px;
    margin: 2px;
}}
QScrollBar::handle:vertical:hover {{ background: {p['text_dim']}; }}
QScrollBar:horizontal {{
    background: {p['bg']};
    height: 11px;
    margin: 0;
}}
QScrollBar::handle:horizontal {{
    background: {p['border']};
    border-radius: 5px;
    min-width: 24px;
    margin: 2px;
}}
QScrollBar::add-line, QScrollBar::sub-line {{ width: 0; height: 0; }}
QScrollBar::add-page, QScrollBar::sub-page {{ background: transparent; }}
QSplitter::handle {{ background: {p['border']}; }}
QSplitter::handle:horizontal {{ width: 1px; }}
QSplitter::handle:vertical {{ height: 1px; }}
QLabel[role="dim"] {{ color: {p['text_dim']}; }}
QLabel[role="title"] {{ font-size: 14px; font-weight: 600; }}
QFrame[role="card"] {{
    background: {p['surface']};
    border: 1px solid {p['border']};
    border-radius: 6px;
}}
QFrame[role="navbar"] {{
    background: {p['toolbar_bg']};
    border-bottom: 1px solid {p['border']};
}}
QFrame[role="navbar"] QToolButton {{ padding: 5px 8px; border: none; border-bottom: 2px solid transparent; border-radius: 0; }}
QFrame[role="navbar"] QToolButton:checked {{ background: transparent; color: {p['text']}; border-bottom: 2px solid {p['accent']}; }}
QFrame[role="navbar"] QToolButton:hover {{ background: {p['surface2']}; }}
QProgressBar {{
    border: 1px solid {p['border']};
    border-radius: 3px;
    background: {p['surface2']};
    text-align: center;
}}
QProgressBar::chunk {{ background: {p['accent']}; }}
"""


def apply():
    """Apply colors in one visual commit while retaining the stylesheet geometry."""
    from contextlib import nullcontext
    from ui.theme_palette import native_palette,matches,hold_updates,refresh_palette_widgets
    app=QApplication.instance()
    with hold_updates(app) if app is not None else nullcontext():
        if app is not None:
            desired=ui_font(9)
            if app.font()!=desired:app.setFont(desired)
            sheet=stylesheet();colors=native_palette(palette())
            if app.styleSheet()!=sheet:
                app.setPalette(colors);app.setStyleSheet(sheet)
            elif not matches(app.palette(),colors):refresh_palette_widgets(app,colors)
        for entry in list(_subscribers):
            cb=entry.get()
            if cb is None:
                _subscribers.remove(entry)
                continue
            owner = getattr(cb, "__self__", None)
            if owner is not None:
                try:
                    import shiboken6
                    if not shiboken6.isValid(owner):
                        _subscribers.remove(entry)
                        continue
                except Exception:
                    pass
            try:
                cb()
            except RuntimeError:
                # underlying C++ widget was deleted
                if entry in _subscribers:
                    _subscribers.remove(entry)
            except Exception as exc:  # pragma: no cover
                print(f"[theme] subscriber error: {exc}", file=sys.stderr)


def refresh_widget(w):
    """Force a widget to re-evaluate dynamic properties after theme change."""
    try:
        w.style().unpolish(w)
        w.style().polish(w)
        w.update()
    except Exception:
        pass
