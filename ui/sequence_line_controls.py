"""Visible wrapping controls, also updated by keyboard-driven width changes."""
from PySide6.QtCore import QObject,Qt
from PySide6.QtWidgets import QToolButton,QInputDialog
from ui.view_icons import bind_button


class SequenceLineControls(QObject):
    def __init__(self,viewer,width_menu):
        super().__init__(viewer);self.viewer=viewer;self.last_fixed=60
        self.wrap=QToolButton();self.wrap.setCheckable(True);self.wrap.setChecked(True)
        self.wrap.setText('Wrap to Window');self.wrap.setAccessibleName('Wrap to Window')
        self.wrap.setToolTip('Wrap to Window: fit the sequence to the available width.')
        bind_button(self.wrap,'wrap_lines');self.wrap.setToolButtonStyle(Qt.ToolButtonIconOnly)
        self.fixed=QToolButton();self.fixed.setCheckable(True);self.fixed.setPopupMode(QToolButton.MenuButtonPopup)
        self.fixed.setAccessibleName('Fixed Line Width');self.fixed.setToolTip('Use a fixed number of bases per line. Use the arrow to choose a preset or custom width.')
        self.fixed.setMenu(width_menu);bind_button(self.fixed,'fixed_lines');self.fixed.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        width_menu.addSeparator();self.custom=width_menu.addAction('Custom Width…',self.choose_custom)
        self.custom.setCheckable(True);self.custom.setData('custom')
        self.wrap.clicked.connect(lambda:self.viewer.canvas().set_line_width(None if self.wrap.isChecked() else self.last_fixed))
        self.fixed.clicked.connect(lambda:self.viewer.canvas().set_line_width(self.last_fixed if self.fixed.isChecked() else None))
        viewer.canvas().line_width_changed.connect(self.sync);self.sync()

    def sync(self,*_):
        width=self.viewer.canvas()._fixed_width
        if width is not None:self.last_fixed=width
        self.wrap.setChecked(width is None);self.fixed.setChecked(width is not None)
        self.fixed.setText(f'{width or self.last_fixed} bases')
        for action in self.viewer._width_group.actions():action.setChecked(action.data()==(width or 0))
        custom=width is not None and width not in (50,60,70,80,100)
        self.custom.setChecked(custom);self.custom.setText(f'Custom Width ({width} bases)…' if custom else 'Custom Width…')

    def choose_custom(self):
        width,ok=QInputDialog.getInt(self.viewer,'Fixed Line Width','Bases per line:',self.viewer.canvas()._fixed_width or self.last_fixed,10,1000,1)
        if ok:self.viewer.canvas().set_line_width(width)
