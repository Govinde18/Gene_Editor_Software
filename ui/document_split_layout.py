"""Remember the two map/sequence arrangements without altering biological data."""
from PySide6.QtCore import QObject, Qt
from PySide6.QtGui import QAction, QActionGroup
from PySide6.QtWidgets import QMenu, QToolButton
from ui.view_icons import bind_button


class DocumentSplitLayout(QObject):
    MODES = {'top-bottom': Qt.Vertical, 'side-by-side': Qt.Horizontal}

    def __init__(self, tab):
        super().__init__(tab)
        self.tab = tab
        self.mode = 'top-bottom'
        self._updating = False
        self.ratios = {'top-bottom': [438, 562], 'side-by-side': [500, 500]}
        button = tab._split_button
        button.setText('Split Window')
        button.setPopupMode(QToolButton.MenuButtonPopup)
        button.setToolTip('Split Window (Ctrl+/). Use the arrow for side-by-side or top-bottom views.')
        button.setAccessibleName('Split Window')
        button.setProperty('neutralCheckedIcon',True)
        bind_button(button, 'split_top_bottom')
        button.setToolButtonStyle(Qt.ToolButtonIconOnly)
        self.menu = QMenu(button)
        self.group = QActionGroup(self.menu); self.group.setExclusive(True)
        self.actions = {}
        for mode, label in (('top-bottom', 'Top–Bottom'), ('side-by-side', 'Side-by-Side')):
            action = QAction(label, self.menu, checkable=True)
            action.setChecked(mode == self.mode)
            action.triggered.connect(lambda checked=False, mode=mode: self.set_mode(mode))
            self.group.addAction(action); self.menu.addAction(action); self.actions[mode] = action
        button.setMenu(self.menu)
        tab._left_split.setChildrenCollapsible(False)
        tab._left_split.splitterMoved.connect(self.remember)

    def remember(self, *_):
        tab = self.tab
        if self._updating or not tab._split_view or tab._left_split.isHidden() or tab.map.isHidden() or tab.seq_viewer.isHidden():
            return
        sizes = tab._left_split.sizes()
        if len(sizes) == 2 and min(sizes) > 0:
            first = max(1, min(999, round(1000*sizes[0]/sum(sizes))))
            self.ratios[self.mode] = [first, 1000-first]

    def apply(self):
        self.tab._left_split.setOrientation(self.MODES[self.mode])
        split=self.tab._left_split
        span=(split.width() if self.mode=='side-by-side' else split.height())-split.handleWidth()
        first=max(1,round(max(2,span)*self.ratios[self.mode][0]/1000))
        # setSizes takes pixels. Passing normalized weights first clamps those
        # weights to child minimum sizes, then scales the wrong proportion.
        split.setSizes([first,max(1,span-first)])
        self.actions[self.mode].setChecked(True)
        binding = self.tab._split_button._gge_icon_binding
        binding.kind = 'split_side_by_side' if self.mode == 'side-by-side' else 'split_top_bottom'
        binding.refresh()

    def set_mode(self, mode, enable=True):
        if mode not in self.MODES:
            raise ValueError('Choose top-bottom or side-by-side split view.')
        self.remember()
        self.mode = mode
        # Update the orientation before showing both panes to avoid a transient
        # narrow sequence pane being rewrapped in the previous arrangement.
        self._updating = True
        try:
            self.tab._left_split.setOrientation(self.MODES[mode])
            if enable: self.tab.set_split_view(True)
            self.apply()
        finally: self._updating = False

    def capture(self):
        self.remember()
        return {'split_orientation': self.mode,
                'split_ratios': {key: list(value) for key, value in self.ratios.items()}}

    def restore(self, data):
        # Input has already passed the shared native/recovery display validator.
        for key, value in data.get('split_ratios', {}).items(): self.ratios[key] = list(value)
        self.mode = data.get('split_orientation', 'top-bottom')
        self.apply()
