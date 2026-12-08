"""Create expensive tab workspaces on demand without losing their state."""
from collections.abc import Sequence
from PySide6.QtWidgets import QWidget

class LazyTabPages(Sequence):
    def __init__(self,tabs,specifications,eager_first=True):
        self.tabs=tabs;self.specifications=list(specifications);self._widgets={};self._placeholders={};self._building=set()
        blocked=tabs.blockSignals(True)
        try:
            for index,(title,factory) in enumerate(self.specifications):
                page=QWidget();page.setProperty('workspace_slot',index);self._placeholders[index]=page;tabs.addTab(page,title)
        finally:tabs.blockSignals(blocked)
        tabs.currentChanged.connect(self._ensure_current)
        if eager_first and len(self):self.get(0)
    def __len__(self):return len(self.specifications)
    def __getitem__(self,index):
        if isinstance(index,slice):return tuple(self.get(i) for i in range(*index.indices(len(self))))
        return self.get(index)
    def __contains__(self,widget):return any(value is widget for value in self._widgets.values())
    def index(self,widget):
        for index,value in self._widgets.items():
            if value is widget:return index
        raise ValueError('Workspace has not been created by this collection.')
    def created(self):return tuple(self._widgets.items())
    def current_slot(self):
        page=self.tabs.currentWidget();return page.property('workspace_slot') if page is not None else None
    def _ensure_current(self,*_):
        slot=self.current_slot()
        if isinstance(slot,int):self.get(slot)
    def get(self,index):
        if index<0:index+=len(self)
        if not 0<=index<len(self):raise IndexError(index)
        if index in self._widgets:return self._widgets[index]
        if index in self._building:raise RuntimeError('Recursive workspace construction.')
        placeholder=self._placeholders[index];position=self.tabs.indexOf(placeholder)
        if position<0:raise RuntimeError('The workspace placeholder is no longer available.')
        self._building.add(index)
        try:widget=self.specifications[index][1]()
        finally:self._building.remove(index)
        widget.setProperty('workspace_slot',index);self._widgets[index]=widget
        current=self.tabs.currentIndex();blocked=self.tabs.blockSignals(True)
        try:
            self.tabs.removeTab(position);self.tabs.insertTab(position,widget,self.specifications[index][0]);self.tabs.setCurrentIndex(current)
        finally:self.tabs.blockSignals(blocked)
        self._placeholders.pop(index);placeholder.deleteLater();return widget
    def select(self,index):self.tabs.setCurrentWidget(self.get(index))
