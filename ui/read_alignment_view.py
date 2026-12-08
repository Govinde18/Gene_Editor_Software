"""Viewport-painted reference/read panel; insertion markers preserve coordinates."""
from bisect import bisect_left, bisect_right
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPainter, QColor, QFontMetrics
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QLabel,
    QPushButton, QComboBox, QCheckBox, QAbstractScrollArea)
import ui.theme as theme


class ReadCanvas(QAbstractScrollArea):
    position_clicked = Signal(int)

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.start = self.position = 0
        self.gutter, self.cell_width, self.columns = 180, 12, 60
        self.row_height = 28
        self.setMinimumHeight(120)
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.StrongFocus)
        self.verticalScrollBar().valueChanged.connect(lambda _: self.viewport().update())

    def layout_rows(self):
        fm = QFontMetrics(theme.mono_font(11))
        self.cell_width = max(8, fm.horizontalAdvance("A")+2)
        self.columns = max(10, (self.viewport().width()-self.gutter-12)//self.cell_width)
        self.start = (self.position//self.columns)*self.columns
        read_height=max(1,self.viewport().height()-3*self.row_height)
        self.verticalScrollBar().setRange(0, max(0,len(self.owner.visible_reads())*self.row_height-read_height))
        self.verticalScrollBar().setPageStep(read_height)
        self.viewport().update()

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.layout_rows()

    def paintEvent(self, event):
        p = QPainter(self.viewport())
        p.fillRect(self.viewport().rect(), QColor(theme.c("surface")))
        if not self.owner.result:
            p.setPen(QColor(theme.c("text_dim")))
            p.drawText(self.viewport().rect().adjusted(15,10,-15,-10), Qt.AlignLeft|Qt.AlignTop|Qt.TextWordWrap,
                       "No aligned reads. Choose Read Coverage, align your reads, then click Show in Sequence.")
            return
        reference = self.owner.reference
        end = min(len(reference),self.start+self.columns)
        yoff = self.verticalScrollBar().value()
        p.setFont(theme.ui_font(9)); p.setPen(QColor(theme.c("text_dim")))
        p.drawText(8,18,f"Reference {self.start+1:,}–{end:,}")
        for pos in range(self.start,end):
            x = self.gutter+(pos-self.start)*self.cell_width
            if pos == self.start or (pos+1)%10 == 0:
                p.drawText(x,18,str(pos+1))
        p.drawText(8,47,"Original sequence")
        p.drawText(8,75,"Read depth")
        p.setFont(theme.mono_font(11))
        for pos in range(self.start,end):
            x = self.gutter+(pos-self.start)*self.cell_width
            if pos == self.position:
                p.fillRect(x-1,24,self.cell_width,24,QColor(theme.c("selection")))
            p.setPen(QColor(theme.c("text"))); p.drawText(x,47,reference[pos])
            depth = self.owner.result["depth"][pos]
            if depth:
                h = int(18*depth/max(1,self.owner.result["max_depth"]))
                p.fillRect(x,76-h,self.cell_width-1,h,QColor(theme.c("accent")))
            else:
                p.setPen(QColor(theme.c("warning")));p.drawLine(x,76,x+self.cell_width-2,76)
        # Keep coordinate, reference and depth rows visible while reads scroll.
        pinned=3*self.row_height
        p.setClipRect(0,pinned,self.viewport().width(),max(0,self.viewport().height()-pinned))
        for row, read in enumerate(self.owner.visible_reads()):
            baseline = (row+3)*self.row_height+18-yoff
            if baseline < -self.row_height or baseline > self.viewport().height()+self.row_height: continue
            p.setFont(theme.ui_font(9));p.setPen(QColor(theme.c("text_dim")))
            label = ("→ " if read["strand"]==1 else "← ")+read["name"]
            p.drawText(8,baseline,QFontMetrics(p.font()).elidedText(label,Qt.ElideRight,self.gutter-16))
            p.setFont(theme.mono_font(11))
            for pos in range(self.start,end):
                base = read["cells"].get(pos)
                if base is None: continue
                x = self.gutter+(pos-self.start)*self.cell_width
                difference = base != reference[pos] or base not in "ACGT"
                color = theme.c("danger") if difference else theme.c("text_dim")
                if difference and self.owner.highlight.isChecked():
                    fill = QColor(color);fill.setAlpha(45)
                    p.fillRect(x-1,baseline-17,self.cell_width,23,fill)
                p.setPen(QColor(color))
                p.drawText(x,baseline,base if difference or self.owner.matches.isChecked() else "·")
            for after, inserted in read["insertions_by_position"].items():
                anchor = max(0,after-1)
                if self.start<=anchor<end:
                    x=(self.gutter-4 if after==0 else self.gutter+(anchor-self.start+1)*self.cell_width-3)
                    p.setFont(theme.mono_font(8));p.setPen(QColor(theme.c("warning")))
                    p.drawText(x,baseline-10,"+");p.setFont(theme.mono_font(11))

    def _position_at(self, event):
        if event.position().x()<self.gutter: return None
        pos = self.start+int((event.position().x()-self.gutter)//self.cell_width)
        return pos if 0<=pos<len(self.owner.reference) else None

    def mousePressEvent(self, event):
        pos = self._position_at(event)
        if event.button()==Qt.LeftButton and pos is not None:
            self.position_clicked.emit(pos)

    def mouseMoveEvent(self, event):
        pos = self._position_at(event)
        row = int((event.position().y()+self.verticalScrollBar().value())//self.row_height)-3
        reads = self.owner.visible_reads()
        text = ""
        if pos is not None and 0<=row<len(reads):
            read = reads[row]
            base = read["cells"].get(pos,"uncovered")
            text = f'{read["name"]}\nReference {pos+1}: {self.owner.reference[pos]} → {base}'
            inserted=read["insertions_by_position"].get(pos+1)
            if inserted: text+=f"\nInsertion after {pos+1}: {inserted}"
            if pos==0 and 0 in read["insertions_by_position"]:
                text+=f'\nInsertion before first base: {read["insertions_by_position"][0]}'
        self.viewport().setToolTip(text)
        super().mouseMoveEvent(event)

    def keyPressEvent(self, event):
        if event.key() in (Qt.Key_Left,Qt.Key_Right):
            delta = -1 if event.key()==Qt.Key_Left else 1
            if self.owner.reference:
                self.position_clicked.emit(max(0,min(len(self.owner.reference)-1,self.position+delta)))
            return
        super().keyPressEvent(event)


class ReadAlignmentView(QWidget):
    position_requested = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.reference, self.result, self.reads = "", None, []
        self.difference_positions = []
        layout = QVBoxLayout(self);layout.setContentsMargins(4,2,4,2);layout.setSpacing(2)
        row = QHBoxLayout()
        row.addWidget(QLabel("Aligned reads"))
        self.selector = QComboBox();self.selector.setMinimumWidth(130);self.selector.setMaximumWidth(260)
        self.selector.addItem("All aligned reads");self.selector.currentIndexChanged.connect(self._selection_changed)
        row.addWidget(self.selector)
        self.previous = QPushButton("◀ Difference");self.previous.clicked.connect(lambda:self.jump_difference(-1))
        self.next = QPushButton("Difference ▶");self.next.clicked.connect(lambda:self.jump_difference(1))
        row.addWidget(self.previous);row.addWidget(self.next)
        self.matches=QCheckBox("Show matches");self.highlight=QCheckBox("Highlight differences")
        self.highlight.setChecked(True)
        for control in (self.matches,self.highlight):
            control.toggled.connect(lambda *_:self.canvas.viewport().update());row.addWidget(control)
        row.addStretch();layout.addLayout(row)
        self.canvas = ReadCanvas(self);self.canvas.position_clicked.connect(self.position_requested)
        layout.addWidget(self.canvas,1)
        self.status=QLabel("Linear reference; + marks an insertion; − marks a deletion; dots are exact matches.")
        self.status.setWordWrap(True);layout.addWidget(self.status)
        self._selection_changed()

    def visible_reads(self):
        selected=self.selector.currentIndex()
        return self.reads if selected<=0 else self.reads[selected-1:selected]

    def set_result(self, reference, result):
        if result["length"]!=len(reference): raise ValueError("Alignment reference length changed")
        self.reference, self.result = reference, result
        self.reads=[]
        for read in result["reads"]:
            if read["status"]!="placed":continue
            cells={}
            for segment in read.get("segments",[]):
                cells.update(enumerate(segment["sequence"],segment["start"]))
            self.reads.append(dict(read,cells=cells,insertions_by_position={r["after"]:r["sequence"] for r in read.get("insertions",[])}))
        self.selector.blockSignals(True);self.selector.clear();self.selector.addItem("All aligned reads")
        self.selector.addItems([r["name"] for r in self.reads]);self.selector.blockSignals(False)
        self._selection_changed()

    def clear(self):
        self.reference,self.result,self.reads="",None,[]
        self.selector.blockSignals(True);self.selector.clear();self.selector.addItem("All aligned reads");self.selector.blockSignals(False)
        self._selection_changed()

    def _selection_changed(self, *_):
        # Use row identity rather than read names, which need not be unique.
        positions=set()
        for read in self.visible_reads():
            for pos,base in read["cells"].items():
                if base!=self.reference[pos] or base not in "ACGT":positions.add(pos)
            for after in read["insertions_by_position"]:positions.add(max(0,min(len(self.reference)-1,after-1)))
        self.difference_positions=sorted(positions)
        self.previous.setEnabled(bool(positions));self.next.setEnabled(bool(positions))
        self.status.setText(f"{len(self.visible_reads())} reads | {len(positions)} differing reference positions | + insertion; − deletion; dots exact matches. Native saves/recovery retain this review; editing the reference clears it.")
        self.canvas.layout_rows()

    def set_position(self, position):
        self.canvas.position=max(0,min(position,max(0,len(self.reference)-1)))
        self.canvas.layout_rows()

    def jump_difference(self, direction):
        positions=self.difference_positions
        if not positions:return
        current=self.canvas.position
        index=bisect_right(positions,current) if direction>0 else bisect_left(positions,current)-1
        target=positions[index%len(positions)]
        self.position_requested.emit(target)
        # Bring a read carrying this discrepancy into view in a short panel.
        for row,read in enumerate(self.visible_reads()):
            base=read["cells"].get(target)
            insertion=target+1 in read["insertions_by_position"] or (target==0 and 0 in read["insertions_by_position"])
            if insertion or (base is not None and (base!=self.reference[target] or base not in "ACGT")):
                bar=self.canvas.verticalScrollBar()
                available=max(1,self.canvas.viewport().height()-3*self.canvas.row_height)
                top=row*self.canvas.row_height;bottom=top+self.canvas.row_height
                if top<bar.value():bar.setValue(top)
                elif bottom>bar.value()+available:bar.setValue(bottom-available)
                break
