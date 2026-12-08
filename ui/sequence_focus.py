"""Small source-coordinate focus controls shared by document and cloning previews."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QWidget,QHBoxLayout,QLabel,QSpinBox,QCheckBox,QToolButton


class SequenceFocusControls(QWidget):
    def __init__(self,viewer):
        super().__init__(viewer);self.viewer=viewer;self.canvas=viewer.canvas();self._source=None;self.setObjectName('sequenceFocusControls')
        layout=QHBoxLayout(self);layout.setContentsMargins(7,4,7,4);layout.setSpacing(5)
        self.enabled=QCheckBox('Focus on Region');layout.addWidget(self.enabled)
        layout.addWidget(QLabel('From:'));self.start=QSpinBox();layout.addWidget(self.start)
        layout.addWidget(QLabel('to:'));self.end=QSpinBox();layout.addWidget(self.end)
        for box in (self.start,self.end):box.setRange(1,1);box.setKeyboardTracking(False);box.setMinimumWidth(85);box.setGroupSeparatorShown(True);box.editingFinished.connect(self.apply)
        self.length=QLabel();layout.addWidget(self.length)
        self.message=QLabel();self.message.setWordWrap(True);layout.addWidget(self.message,1)
        self.close_button=QToolButton();self.close_button.setText('×');self.close_button.setAccessibleName('Close Focus on Region');self.close_button.clicked.connect(self.close_focus);layout.addWidget(self.close_button)
        self.enabled.toggled.connect(self.apply);self.canvas.focus_region_changed.connect(self.changed)
        viewer.sequence_ready.connect(lambda *_:self.changed(self.canvas._focus_region))
        self.hide()

    def toggle(self):
        if not self.isHidden():self.close_focus();return
        source=self.viewer.sequence
        if source is None or not len(source):return
        ranges=self.canvas.selected_ranges();start,end=0,len(source)
        if len(ranges)==1:start,end=ranges[0]
        elif len(ranges)==2 and source.is_circular:
            high=next((part for part in ranges if part[1]==len(source)),None);low=next((part for part in ranges if part[0]==0),None)
            if high and low:start,end=high[0],low[1]
        for box,value in ((self.start,start+1),(self.end,end)):
            box.blockSignals(True);box.setMaximum(len(source));box.setValue(value);box.blockSignals(False)
        self.enabled.blockSignals(True);self.enabled.setChecked(True);self.enabled.blockSignals(False)
        self.show();self.apply();self.start.setFocus();self.start.selectAll()

    def apply(self,*_):
        source=self.viewer.sequence
        if source is None or not len(source):self.close_focus();return
        if not self.enabled.isChecked():self.canvas.set_focus_region();self.message.setText('Full sequence');self.length.clear();return
        try:self.canvas.set_focus_region(self.start.value()-1,self.end.value())
        except ValueError as error:self.message.setText(str(error));return
        self.changed(self.canvas._focus_region)

    def changed(self,region):
        source=self.viewer.sequence
        if source is not self._source:
            self._source=source;n=max(1,len(source) if source is not None else 0)
            for box,value in ((self.start,1),(self.end,n)):
                box.blockSignals(True);box.setMaximum(n);box.setValue(value);box.blockSignals(False)
        self.enabled.blockSignals(True);self.enabled.setChecked(region is not None);self.enabled.blockSignals(False)
        if region is None:self.length.clear();self.message.setText('Full sequence');return
        for box,value in ((self.start,region.start+1),(self.end,region.end)):
            box.blockSignals(True);box.setMaximum(region.length);box.setValue(value);box.blockSignals(False)
        self.length.setText(f'{region.size:,} bp')
        self.message.setText('Across origin: both ends shown in reference order.' if region.start>=region.end else 'Original coordinates retained.')

    def close_focus(self):self.canvas.set_focus_region();self.hide();self.canvas.setFocus()
