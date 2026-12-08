"""Side-by-side whole-document orientation preview before an undoable change."""
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QSpinBox,
    QWidget,QDialogButtonBox,QPlainTextEdit)
from PySide6.QtCore import Qt
from ui.map_widget import MapWidget
from core.sequence_orientation import orient_sequence
import ui.theme as theme


class SequenceOrientationDialog(QDialog):
    def __init__(self,sequence,operation,origin=0,parent=None):
        super().__init__(parent)
        self.source=sequence.clone();self.operation=operation;self.result=None
        self.setWindowTitle("Reverse Complement Entire DNA" if operation=="reverse_complement" else "Set Circular Sequence Start")
        self.resize(1040,680);layout=QVBoxLayout(self)
        intro=QLabel("Re-express the entire molecule. Feature coding sequences and ordered primer oligos are preserved.\n"
            "Supported translation exceptions are updated after DNA/protein checks.\n"
            "Text coordinates in descriptions/notes are unchanged. Undo restores the original document.")
        intro.setWordWrap(True);layout.addWidget(intro)
        source_label=QLabel(f"Source: {sequence.name} · {len(sequence):,} bp");source_label.setTextFormat(Qt.PlainText)
        source_label.setWordWrap(True);layout.addWidget(source_label)
        controls=QHBoxLayout();self.origin=QSpinBox(self);self.origin.setRange(1,max(1,len(sequence)))
        self.origin.setValue(max(1,min(len(sequence),origin+1)))
        if operation=="rotate_origin":
            controls.addWidget(QLabel("Existing base that becomes new base 1:"));controls.addWidget(self.origin)
            controls.addStretch();layout.addLayout(controls)
        else:self.origin.hide()
        maps=QHBoxLayout()
        for title,attribute in (("Original","original_map"),("Preview","preview_map")):
            panel=QWidget();panel_layout=QVBoxLayout(panel);panel_layout.addWidget(QLabel(title))
            widget=MapWidget();setattr(self,attribute,widget);panel_layout.addWidget(widget);maps.addWidget(panel,1)
        layout.addLayout(maps,1)
        display_source=self.source.clone();display_source.name="Original"
        self.original_map.set_sequence(display_source)
        self.bases=QPlainTextEdit();self.bases.setReadOnly(True);self.bases.setFont(theme.mono_font(10));self.bases.setMaximumHeight(85)
        layout.addWidget(self.bases)
        self.summary=QLabel();self.summary.setTextFormat(Qt.PlainText);self.summary.setWordWrap(True);layout.addWidget(self.summary)
        hint=QLabel("Feature/primer preview. Restriction sites and sequence translations recompute when applied.")
        hint.setWordWrap(True);layout.addWidget(hint)
        buttons=QDialogButtonBox(QDialogButtonBox.Apply|QDialogButtonBox.Cancel)
        self.apply_button=buttons.button(QDialogButtonBox.Apply);self.apply_button.clicked.connect(self.accept)
        buttons.rejected.connect(self.reject);layout.addWidget(buttons)
        self.origin.valueChanged.connect(self._update);self._update()

    def _update(self):
        try:
            self.result=orient_sequence(self.source,self.operation,self.origin.value()-1)
            display_result=self.result.clone();display_result.name="Preview"
            self.preview_map.set_sequence(display_result)
            self.bases.setPlainText("Preview bases 1–"+str(min(90,len(self.result)))+":\n"+self.result.seq[:90])
            split=sum(len(feature.parts)>1 for feature in self.result.features)
            self.summary.setText(f"{len(self.result):,} bp · {len(self.result.features)} {'feature' if len(self.result.features)==1 else 'features'} · {len(self.result.primers)} {'primer' if len(self.result.primers)==1 else 'primers'} · {split} joined {'feature' if split==1 else 'features'}. "
                "Length and topology are preserved. Primers keep their ordered sequences.")
            evidence=getattr(self.result,'_orientation_summary',{})
            if evidence.get('verified_coding_features') or evidence.get('review_coding_features'):
                self.summary.setText(self.summary.text()+f" Programmed translations verified in {evidence.get('verified_coding_features',0)} {'feature' if evidence.get('verified_coding_features')==1 else 'features'}; {evidence.get('review_coding_features',0)} retain translation review markers.")
            self.apply_button.setEnabled(True)
        except ValueError as error:
            self.result=None;self.bases.clear();self.summary.setText(str(error));self.apply_button.setEnabled(False)

    def accept(self):
        if self.result is not None:super().accept()
