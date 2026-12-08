"""History panel: list of edits with timestamp, type, position; jump + undo."""

from __future__ import annotations
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QTableWidget, QTableWidgetItem,
    QHeaderView, QAbstractItemView, QPushButton, QToolButton,QTabWidget,QGraphicsView,QGraphicsScene,QGraphicsRectItem,QGraphicsLineItem,QGraphicsTextItem,QInputDialog,QMessageBox,
)
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor, QFont,QPen,QBrush,QPainter

import ui.theme as theme


_KIND_ICON = {
    'load':'import','insert':'add','delete':'delete','replace':'edit',
    'feature':'features','primer':'primers','topology':'map','orientation':'rotate_left',
}


class HistoryPanel(QWidget):
    jump_requested = Signal(int)
    construct_requested=Signal(object)

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self._entries = []
        self._build_ui()
        theme.subscribe(self._refresh_palette)
        core_engine.subscribe("history_changed", self.refresh)
        core_engine.subscribe("sequence_loaded", lambda s: self.refresh())

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        tb = QHBoxLayout()
        from ui.view_icons import bind_button
        self._btn_undo = QPushButton("Undo");bind_button(self._btn_undo,'undo')
        self._btn_undo.clicked.connect(self.core.undo)
        self._btn_redo = QPushButton("Redo");bind_button(self._btn_redo,'redo')
        self._btn_redo.clicked.connect(self.core.redo)
        tb.addWidget(self._btn_undo)
        tb.addWidget(self._btn_redo)
        checkpoint=QPushButton('Save Construct Step…');checkpoint.clicked.connect(self._checkpoint)
        self._restore=QPushButton('Restore as New Document');self._restore.setEnabled(False);self._restore.clicked.connect(self._restore_selected)
        tb.addStretch()
        self._lbl = QLabel("")
        self._lbl.setProperty("role", "dim")
        tb.addWidget(self._lbl)
        layout.addLayout(tb)
        steps=QHBoxLayout();steps.addWidget(checkpoint);steps.addWidget(self._restore);steps.addStretch();layout.addLayout(steps)

        self._table = QTableWidget(0, 5)
        self._table.setHorizontalHeaderLabels(["Time", "Type", "Description", "Position", ""])
        hh = self._table.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(1, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(2, QHeaderView.Stretch)
        hh.setSectionResizeMode(3, QHeaderView.ResizeToContents)
        hh.setSectionResizeMode(4, QHeaderView.ResizeToContents)
        self._table.verticalHeader().setVisible(False)
        self._table.verticalHeader().setDefaultSectionSize(24)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.cellClicked.connect(self._on_click)
        self._tabs=QTabWidget();layout.addWidget(self._tabs,1)
        self._scene=QGraphicsScene(self);self._graph=QGraphicsView(self._scene)
        self._graph.setRenderHint(QPainter.Antialiasing);self._scene.selectionChanged.connect(self._selected_step)
        self._tabs.addTab(self._graph,'Linked Constructs');self._tabs.addTab(self._table,'Session Audit')

        hint = QLabel("Click an entry to jump to that position. “Undo to here” reverts this edit and everything after it.")
        hint.setProperty("role", "dim")
        hint.setWordWrap(True)
        layout.addWidget(hint)

    def refresh(self):
        self._entries = list(self.core.history)
        self._table.setRowCount(0)
        dim = QColor(theme.c("text_dim"))
        undoable = [h for h in self._entries if h.command is not None]
        for h in reversed(self._entries):
            r = self._table.rowCount()
            self._table.insertRow(r)
            t = QTableWidgetItem(h.time_str)
            t.setToolTip(h.date_str)
            self._table.setItem(r, 0, t)
            from ui.view_icons import view_icon
            k = QTableWidgetItem(h.kind.capitalize());k.setIcon(view_icon(_KIND_ICON.get(h.kind,'edit')))
            self._table.setItem(r, 1, k)
            d = QTableWidgetItem(h.description)
            self._table.setItem(r, 2, d)
            pos = QTableWidgetItem(f"{h.position + 1:,}" if h.kind != "load" else "")
            pos.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self._table.setItem(r, 3, pos)
            if h.undone:
                f = QFont(); f.setStrikeOut(True)
                for c in range(4):
                    self._table.item(r, c).setFont(f)
                    self._table.item(r, c).setForeground(dim)
            if h.command is not None and not h.undone:
                b = QToolButton()
                b.setText("Undo to here")
                b.setToolTip(h.description)
                b.clicked.connect(lambda _=False, e=h: self._undo_to(e))
                self._table.setCellWidget(r, 4, b)
        self._btn_undo.setEnabled(self.core.can_undo)
        self._btn_redo.setEnabled(self.core.can_redo)
        n_edit = len([h for h in undoable if not h.undone])
        self._lbl.setText(f"{n_edit} edit{'s' if n_edit != 1 else ''}  •  {len(self._entries)} events")
        self._refresh_graph()

    def _refresh_palette(self):
        """Retain scene items, selected snapshots and scroll position on theme changes."""
        from ui.view_icons import view_icon
        active=self.core.experiment_history.get('active')
        for item in self._scene.items():
            if isinstance(item,QGraphicsRectItem):
                item.setPen(QPen(QColor(theme.c('accent') if item.data(0)==active else theme.c('border'))))
                item.setBrush(QBrush(QColor(theme.c('surface'))))
            elif isinstance(item,QGraphicsLineItem):item.setPen(QPen(QColor(theme.c('accent')),2))
            elif isinstance(item,QGraphicsTextItem):item.setDefaultTextColor(QColor(theme.c('text')))
        for row,entry in enumerate(reversed(self._entries)):
            if row>=self._table.rowCount():break
            self._table.item(row,1).setIcon(view_icon(_KIND_ICON.get(entry.kind,'edit')))
            for column in range(4):self._table.item(row,column).setForeground(QColor(theme.c('text_dim') if entry.undone else theme.c('text')))
        self._graph.viewport().update()

    def _refresh_graph(self):
        self._restore.setEnabled(False);self._scene.clear();positions={}
        history=self.core.experiment_history;nodes=history.get('nodes',[])
        if not nodes:
            label=self._scene.addText('Edit DNA or save a named construct step to begin linked history.');label.setDefaultTextColor(QColor(theme.c('text')));return
        branch=0;previous=None
        for i,node in enumerate(nodes):
            if node['parents'] and node['parents'][-1]!=previous:branch=(branch+1)%3
            x,y=20+branch*320,20+i*100;positions[node['id']]=(x,y)
            for parent in node['parents']:
                if parent in positions:
                    px,py=positions[parent];self._scene.addLine(px+145,py+68,x+145,y,QPen(QColor(theme.c('accent')),2))
            box=self._scene.addRect(0,0,290,68,QPen(QColor(theme.c('accent') if node['id']==history.get('active') else theme.c('border'))),QBrush(QColor(theme.c('surface'))));box.setPos(x,y)
            box.setFlag(QGraphicsRectItem.ItemIsSelectable);box.setData(0,node['id'])
            label=self._scene.addText(f"{node['kind']} · {node['length']:,} bp\n{node['label'][:80]}"+('' if node.get('snapshot') else '\nSnapshot not retained'))
            label.setDefaultTextColor(QColor(theme.c('text')));label.setTextWidth(280);label.setParentItem(box);label.setPos(5,3)
            box.setToolTip(node['label']);previous=node['id']
        if history.get('limit_warning'):
            warning=self._scene.addText(history['limit_warning']);warning.setPos(20,len(nodes)*100+30);warning.setDefaultTextColor(QColor(theme.c('text')))

    def _selected_step(self):
        items=self._scene.selectedItems();self._selected_id=items[0].data(0) if items else None
        node=next((n for n in self.core.experiment_history.get('nodes',[]) if n['id']==self._selected_id),None)
        self._restore.setEnabled(bool(node and node.get('snapshot')))

    def _checkpoint(self):
        text,ok=QInputDialog.getText(self,'Construct checkpoint','Step name:')
        if ok and text.strip():self.core.checkpoint_construct(text.strip())

    def _restore_selected(self):
        from copy import deepcopy
        from core.experiment_history import unpack_snapshot
        node=next((n for n in self.core.experiment_history.get('nodes',[]) if n['id']==getattr(self,'_selected_id',None)),None)
        if node is None or not node.get('snapshot'):return
        try:
            sequence=unpack_snapshot(node['snapshot']);sequence._saved_provenance=deepcopy(self.core.experiment_history)
            sequence._saved_provenance['active']=node['id'];sequence.name+=' (restored)'
            self.construct_requested.emit(sequence)
        except (ValueError,KeyError) as exc:QMessageBox.warning(self,'Cannot restore construct',str(exc))

    def _on_click(self, row: int, col: int):
        idx = len(self._entries) - 1 - row
        if 0 <= idx < len(self._entries):
            h = self._entries[idx]
            if h.kind != "load":
                self.jump_requested.emit(h.position)

    def _undo_to(self, entry):
        self.core.undo_to(entry)
