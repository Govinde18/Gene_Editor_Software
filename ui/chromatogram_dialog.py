"""Interactive ABI chromatograms: real processed traces, calls and Phred quality."""
import bisect
from dataclasses import replace
from PySide6.QtWidgets import (QDialog, QVBoxLayout, QHBoxLayout, QAbstractScrollArea,
    QPushButton, QLabel, QSpinBox, QDoubleSpinBox, QFileDialog, QMessageBox,QComboBox,QInputDialog)
from PySide6.QtCore import Qt, Signal, QPointF, QRectF
from PySide6.QtGui import QPainter, QPainterPath, QColor, QPen
from core.chromatogram import load_chromatogram, trim_calls
from core.sequence import Sequence, COMPLEMENT
import ui.theme as theme

class TraceCanvas(QAbstractScrollArea):
    base_selected = Signal(int)
    def __init__(self):
        super().__init__()
        self.trace=None; self.scale=1.5; self.selected=0; self.threshold=20
        self.setMinimumHeight(260)
        self.horizontalScrollBar().valueChanged.connect(lambda _:self.viewport().update())
    def set_trace(self, trace):
        self.trace=trace; self.selected=0; self.horizontalScrollBar().setValue(0)
        self.update_range();self.viewport().update()
    def update_range(self):
        count=len(self.trace.channels["A"]) if self.trace else 0
        self.horizontalScrollBar().setRange(0,max(0,int(count*self.scale)-self.viewport().width()+40))
        self.horizontalScrollBar().setPageStep(self.viewport().width())
    def resizeEvent(self,event):
        super().resizeEvent(event);self.update_range()
    def goto(self, index):
        if self.trace:
            self.selected=max(0,min(index,len(self.trace.sequence)-1))
            self.horizontalScrollBar().setValue(max(0,int(self.trace.peaks[self.selected]*self.scale-self.viewport().width()/2)))
            self.viewport().update();self.base_selected.emit(self.selected)
    def mousePressEvent(self,event):
        if not self.trace:return
        sample=(event.position().x()+self.horizontalScrollBar().value()-20)/self.scale
        pos=bisect.bisect_left(self.trace.peaks,sample)
        candidates=[i for i in (pos-1,pos) if 0<=i<len(self.trace.peaks)]
        if candidates:self.goto(min(candidates,key=lambda i:abs(self.trace.peaks[i]-sample)))
    def paintEvent(self,event):
        painter=QPainter(self.viewport());painter.fillRect(self.viewport().rect(),QColor(theme.c("surface")))
        if not self.trace:
            painter.setPen(QColor(theme.c("text_dim")));painter.drawText(self.viewport().rect(),Qt.AlignCenter,"Open an ABI / AB1 sequencing file to view its chromatogram.");return
        painter.setRenderHint(QPainter.Antialiasing)
        offset=self.horizontalScrollBar().value();width=self.viewport().width();height=self.viewport().height()
        count=len(self.trace.channels["A"])
        start=max(0,int((offset-20)/self.scale)-1);end=min(count,int((offset+width)/self.scale)+2)
        maximum=max(1,max(max(values[start:end],default=1) for values in self.trace.channels.values()))
        baseline=height-22;amplitude=max(20,height-115)
        colors={"A":"#22a55b","C":"#438bfa","G":theme.c("text"),"T":"#e65363"}
        def x(sample):return 20+sample*self.scale-offset
        selected_x=x(self.trace.peaks[self.selected]);painter.fillRect(QRectF(selected_x-6,12,12,height-30),QColor(theme.c("selection")))
        for base,values in self.trace.channels.items():
            path=QPainterPath()
            for index in range(start,end):
                point=QPointF(x(index),baseline-max(0,values[index])/maximum*amplitude)
                if index==start:path.moveTo(point)
                else:path.lineTo(point)
            painter.setPen(QPen(QColor(colors[base]),1.2));painter.drawPath(path)
        painter.setFont(theme.mono_font(10))
        first=bisect.bisect_left(self.trace.peaks,start)
        last=bisect.bisect_right(self.trace.peaks,end)
        for index in range(first,last):
            xx=x(self.trace.peaks[index]);base=self.trace.sequence[index]
            q=self.trace.qualities[index] if self.trace.qualities else None
            if q is not None:
                painter.fillRect(QRectF(xx-3,70-min(q,60)/2,6,min(q,60)/2),QColor(theme.c("success") if q>=self.threshold else theme.c("warning")))
            painter.setPen(QColor(colors.get(base,theme.c("text_dim"))))
            painter.drawText(QPointF(xx-4,25),base)
            if self.scale>=1 or index%5==0:
                painter.setPen(QColor(theme.c("text_dim")));painter.drawText(QPointF(xx-7,43),str(index+1))
        painter.end()

class ChromatogramDialog(QDialog):
    open_sequence = Signal(object)
    saved = Signal()
    closing = Signal()
    changed = Signal()
    def __init__(self,parent=None,path=None):
        super().__init__(parent)
        self.setWindowTitle("Sanger chromatogram");self.resize(1100,640)
        self.trace=None;self._saved_trace=None;self._trace_document=True;self._closed_document=False;self._close_approved=False;self.path=''
        self._states=[];self._state_index=-1
        layout=QVBoxLayout(self);row=QHBoxLayout()
        load=QPushButton("Open ABI / AB1...");load.clicked.connect(self.choose_file);row.addWidget(load)
        row.addWidget(QLabel("Zoom"));self.zoom=QDoubleSpinBox();self.zoom.setRange(.3,8);self.zoom.setSingleStep(.25);self.zoom.setValue(1.5);self.zoom.valueChanged.connect(self.set_zoom);row.addWidget(self.zoom)
        row.addWidget(QLabel("Go to base"));self.position=QSpinBox();self.position.setRange(1,1);self.position.setKeyboardTracking(False);self.position.valueChanged.connect(lambda value:self.canvas.goto(value-1));row.addWidget(self.position)
        self.quality=QSpinBox();self.quality.setRange(0,60);self.quality.setValue(20);self.quality.valueChanged.connect(self.set_quality);row.addWidget(QLabel("Quality threshold"));row.addWidget(self.quality)
        layout.addLayout(row)
        self.status=QLabel("A green · C blue · G foreground · T red. Bars show Phred quality; click a peak to inspect a base.")
        self.status.setWordWrap(True);layout.addWidget(self.status)
        self.canvas=TraceCanvas();self.canvas.base_selected.connect(self.selected);layout.addWidget(self.canvas,1)
        self.trim_label=QLabel("Trimming removes terminal calls below the quality threshold; internal low-quality calls remain.");self.trim_label.setWordWrap(True);layout.addWidget(self.trim_label)
        bottom=QHBoxLayout()
        for text,callback in [("Reverse complement",self.reverse),("Open called DNA in tab",lambda:self.open_calls(False)),("Open trimmed DNA in tab",lambda:self.open_calls(True)),("Export calls FASTA...",self.export), ("Export visible trace PNG...",self.export_image)]:
            button=QPushButton(text);button.clicked.connect(callback);bottom.addWidget(button)
        layout.addLayout(bottom)
        editbar=QHBoxLayout();self.call=QComboBox();self.call.addItems(list('ACGTNRYSWKMBDHV'));editbar.addWidget(self.call)
        for title,callback in [('Correct Selected Call',self.correct),('Delete Call Range…',self.delete_range),('Undo',lambda:self.step(-1)),('Redo',lambda:self.step(1)),('Save Edited Trace…',self.save_trace)]:
            button=QPushButton(title);button.clicked.connect(callback);editbar.addWidget(button)
        layout.addLayout(editbar)
        if path:self.load(path)
    def choose_file(self):
        path,_=QFileDialog.getOpenFileName(self,"Open chromatogram","","Sequencing traces (*.ab1 *.abi *.scf *.ggetrace)")
        if path:self.load(path)
    def load(self,path):
        try:
            trace=load_chromatogram(path)
            if not self.maybe_save():return
            self._saved_trace=trace;self.path=str(path);self._states=[trace];self._state_index=0;self.set_trace(trace)
        except (ValueError,OSError) as exc:QMessageBox.warning(self,"Cannot open chromatogram",str(exc))
    def set_trace(self,trace):
        if self._saved_trace is None:self._saved_trace=trace
        self.trace=trace;self.canvas.set_trace(trace);self.position.setMaximum(max(1,len(trace.sequence)));self.selected(0)
        self.setWindowTitle(f"{trace.name}{' *' if self.dirty else ''} — Sanger chromatogram")
        self.changed.emit()
    @property
    def dirty(self):return self.trace is not None and self.trace != self._saved_trace
    def maybe_save(self):
        if not self.dirty:return True
        result=QMessageBox.question(self,'Unsaved Trace Edits','Save the corrected calls and raw trace before closing?',QMessageBox.Save|QMessageBox.Discard|QMessageBox.Cancel,QMessageBox.Save)
        if result==QMessageBox.Cancel:return False
        return self.save_trace() if result==QMessageBox.Save else True
    def closeEvent(self,event):
        if not self._close_approved and not self.maybe_save():event.ignore();return
        self._close_approved=True;self._closed_document=True;self.closing.emit();self.done(QDialog.Rejected);event.accept()
    def reject(self):
        if not self._close_approved and not self.maybe_save():return
        self._close_approved=True;self._closed_document=True;self.closing.emit();super().reject()
    def set_zoom(self,value):
        self.canvas.scale=value;self.canvas.update_range();self.canvas.goto(self.canvas.selected)
    def set_quality(self,value):
        self.canvas.threshold=value;self.canvas.viewport().update()
    def selected(self,index):
        if not self.trace:return
        self.position.blockSignals(True);self.position.setValue(index+1);self.position.blockSignals(False)
        q=self.trace.qualities[index] if self.trace.qualities else "unavailable"
        if q is None:q='unknown after manual correction'
        self.status.setText(f"{self.trace.name} | {len(self.trace.sequence)} called bases | Base {index+1}: {self.trace.sequence[index]} | Phred Q {q} | Raw traces are unchanged.")
    def reverse(self):
        if not self.trace:return
        count=len(self.trace.channels["A"])
        self.install(replace(self.trace,sequence=self.trace.sequence.translate(COMPLEMENT)[::-1],
            peaks=[count-1-p for p in reversed(self.trace.peaks)],qualities=list(reversed(self.trace.qualities)),
            channels={base:list(reversed(self.trace.channels[base.translate(COMPLEMENT)])) for base in "ACGT"}))
    def install(self,trace):
        if not self._states and self.trace:self._states=[self.trace];self._state_index=0
        self._states=self._states[:self._state_index+1]+[trace];self._states=self._states[-30:];self._state_index=len(self._states)-1;self.set_trace(trace)
    def correct(self):
        if self.trace:
            from core.chromatogram import correct_call
            position=self.canvas.selected;self.install(correct_call(self.trace,position,self.call.currentText()));self.canvas.goto(position)
    def delete_range(self):
        if not self.trace:return
        start,ok=QInputDialog.getInt(self,'Delete Called Bases','First call (1-based)',self.canvas.selected+1,1,len(self.trace.sequence))
        if not ok:return
        end,ok=QInputDialog.getInt(self,'Delete Called Bases','Last call (1-based)',start,start,len(self.trace.sequence))
        if ok:
            try:
                from core.chromatogram import delete_calls
                self.install(delete_calls(self.trace,start-1,end))
            except ValueError as exc:QMessageBox.warning(self,'Cannot delete',str(exc))
    def step(self,direction):
        i=self._state_index+direction
        if 0<=i<len(self._states):self._state_index=i;self.set_trace(self._states[i])
    def save_trace(self):
        if not self.trace:return False
        path,_=QFileDialog.getSaveFileName(self,'Save corrected trace',self.trace.name+'.ggetrace','Native trace (*.ggetrace)')
        if path:
            if not path.lower().endswith('.ggetrace'):path+='.ggetrace'
            try:
                from core.chromatogram import save_chromatogram
                save_chromatogram(self.trace,path)
                self._saved_trace=self.trace;self.path=path;self.set_trace(self.trace);self.saved.emit();return True
            except (OSError,ValueError) as exc:QMessageBox.warning(self,'Trace save failed',str(exc))
        return False
    def open_calls(self,trim):
        if not self.trace:return
        try:
            start,end=trim_calls(self.trace,self.quality.value()) if trim else (0,len(self.trace.sequence))
            self.open_sequence.emit(Sequence(name=self.trace.name+ ("_trimmed" if trim else "_calls"),seq=self.trace.sequence[start:end],topology="linear",
               description=f"Sanger base calls {start+1}..{end}; source {self.trace.name}. No trace re-basecalling performed."))
        except ValueError as exc:QMessageBox.warning(self,"Cannot trim",str(exc))
    def export(self):
        if not self.trace:return
        path,_=QFileDialog.getSaveFileName(self,"Export base calls",self.trace.name+".fasta","FASTA (*.fasta)")
        if path:
            try:
                with open(path,"w",encoding="utf-8") as stream:stream.write(">"+self.trace.name+"\n"+self.trace.sequence+"\n")
            except OSError as exc:QMessageBox.warning(self,"Export failed",str(exc))
    def export_image(self):
        if not self.trace:return
        path,_=QFileDialog.getSaveFileName(self,"Export visible trace","trace.png","PNG (*.png)")
        if path and not self.canvas.viewport().grab().save(path,"PNG"):QMessageBox.warning(self,"Export failed","Cannot save the trace image")
