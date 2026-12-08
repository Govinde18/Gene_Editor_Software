"""Compact Insert/Replace/Delete Bases review, with one atomic undo step."""
from PySide6.QtCore import Qt,QTimer
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPlainTextEdit,
    QRadioButton,QButtonGroup,QCheckBox,QSpinBox,QDialogButtonBox,QMessageBox)
from core.sequence import Sequence
from core.reviewed_edit import pasted_sequence,prepare_edit,ReviewedEditCommand,MAX_INSERT_BASES,edit_fingerprint
import ui.theme as theme


class InsertBasesDialog(QDialog):
    def __init__(self,viewer,text='',*,reverse=False,delete=False,start=None,end=None):
        super().__init__(viewer);self.viewer=viewer;self.canvas=viewer.canvas();self.source=viewer.sequence
        self.fingerprint=edit_fingerprint(self.source);self.original_selection=self.canvas.selected_ranges();self.original_caret=self.canvas.caret()
        selected=self.canvas.selection();self.start,self.end=(selected if selected else (self.original_caret,self.original_caret)) if start is None else (start,end)
        self.delete=delete;self.donor=None;self.plan=None
        self.setWindowTitle(('Delete Bases from ' if delete else 'Replace Bases in ' if self.end>self.start else 'Insert Bases into ')+self.source.name)
        self.resize(530,180 if delete else 450);layout=QVBoxLayout(self)
        action=f'Delete bases {self.start+1:,}–{self.end:,}:' if delete else f'Replace bases {self.start+1:,}–{self.end:,}:' if self.end>self.start else f'Insert before base {self.start+1:,}:'
        label=QLabel(action);label.setFont(theme.ui_font(10,True));layout.addWidget(label)
        self.mode=QButtonGroup(self);self.sequence_mode=QRadioButton('Insert the following sequence:');self.sequence_mode.setChecked(True);self.mode.addButton(self.sequence_mode,0)
        header=QHBoxLayout();header.addWidget(self.sequence_mode);header.addStretch();self.count=QLabel();header.addWidget(self.count);layout.addLayout(header)
        self.text=QPlainTextEdit(text);self.text.setFont(theme.mono_font(10));self.text.setPlaceholderText('Type or paste DNA, single-record FASTA or GenBank…');layout.addWidget(self.text)
        self.reverse=QCheckBox('Reverse complement');self.reverse.setChecked(reverse);layout.addWidget(self.reverse)
        row=QHBoxLayout();self.n_mode=QRadioButton('Insert');self.mode.addButton(self.n_mode,1);row.addWidget(self.n_mode)
        self.n_count=QSpinBox();self.n_count.setRange(1,MAX_INSERT_BASES);self.n_count.setValue(1000);row.addWidget(self.n_count);self.n_label=QLabel("N’s");row.addWidget(self.n_label);row.addStretch();layout.addLayout(row)
        self.summary=QLabel();self.summary.setWordWrap(True);self.summary.setAlignment(Qt.AlignCenter);self.summary.setMinimumHeight(45);self.summary.setTextFormat(Qt.PlainText);layout.addWidget(self.summary)
        self.transfer=QCheckBox('Transfer features, primers, and DNA colors');self.transfer.setChecked(True);layout.addWidget(self.transfer)
        self.notices=QLabel();self.notices.setWordWrap(True);self.notices.setProperty('role','dim');layout.addWidget(self.notices)
        self.buttons=QDialogButtonBox(QDialogButtonBox.Cancel);self.apply_button=self.buttons.addButton('Delete' if delete else 'Replace' if self.end>self.start else 'Insert',QDialogButtonBox.AcceptRole);self.apply_button.setProperty('primary','true')
        self.buttons.accepted.connect(self.accept);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
        self.timer=QTimer(self);self.timer.setSingleShot(True);self.timer.setInterval(120);self.timer.timeout.connect(self.refresh)
        self.text.textChanged.connect(lambda:self.timer.start());self.mode.idToggled.connect(lambda *_:self.refresh());self.n_count.valueChanged.connect(self.refresh)
        self.reverse.toggled.connect(self.refresh);self.transfer.toggled.connect(self.refresh)
        if delete:
            for widget in (self.sequence_mode,self.count,self.text,self.reverse,self.n_mode,self.n_count,self.n_label,self.transfer):widget.hide()
        self.refresh()

    def refresh(self,*_):
        self.timer.stop();self.donor=None;self.apply_button.setEnabled(False);self.count.clear();self.notices.clear()
        self.text.setEnabled(self.sequence_mode.isChecked());self.reverse.setEnabled(self.sequence_mode.isChecked());self.n_count.setEnabled(self.n_mode.isChecked())
        try:
            donor=Sequence(seq='',topology='linear') if self.delete else Sequence(seq='N'*self.n_count.value(),topology='linear') if self.n_mode.isChecked() else pasted_sequence(self.text.toPlainText())
            if not len(donor) and not self.delete:raise ValueError('Enter bases to insert.')
            self.donor=donor;self.count.setText(f'{len(donor):,} bp')
            removed=self.end-self.start;new_length=len(self.source)-removed+len(donor)
            message=f'{removed:,} bp will be deleted.' if self.delete else f'{removed:,} bp will be replaced with {len(donor):,} bp.' if removed else f'{len(donor):,} bp will be inserted.'
            self.summary.setText(message+f'\nResult: {new_length:,} bp')
            self.summary.setStyleSheet(f'padding:8px; background:{theme.c("surface2")}; color:{theme.c("text")}; border:1px solid {theme.c("border")};')
            unbound=sum(not primer.is_bound for primer in donor.primers)
            self.notices.setText((f'Pasted annotations: {len(donor.features)} features, {len(donor.primers)-unbound} bound primers.'+(f' {unbound} unbound primers will not be transferred.' if unbound else '')) if donor.features or donor.primers else '')
            self.transfer.setEnabled(bool(donor.features or donor.primers or donor.dna_colors));self.apply_button.setEnabled(True)
        except ValueError as error:self.summary.setText(str(error));self.summary.setStyleSheet(f'padding:8px; color:{theme.c("danger")};')

    def accept(self):
        self.refresh()
        if self.donor is None:return
        c=self.canvas
        if c.core is None or c.core.sequence is not self.source or self.viewer.sequence is not self.source or edit_fingerprint(self.source)!=self.fingerprint or c.selected_ranges()!=self.original_selection or c.caret()!=self.original_caret:
            self.summary.setText('The document or selection changed. Reopen the edit review.');self.apply_button.setEnabled(False);return
        try:self.plan=prepare_edit(self.source,self.start,self.end,self.donor,reverse=self.reverse.isChecked(),transfer=self.transfer.isChecked())
        except ValueError as error:self.summary.setText(str(error));return
        super().accept()


def review_edit(viewer,text='',*,reverse=False,delete=False,start=None,end=None):
    c=viewer.canvas()
    if c.core is None or viewer.sequence is None or c.annotation_edit_blocked():return False
    dialog=InsertBasesDialog(viewer,text,reverse=reverse,delete=delete,start=start,end=end)
    try:
        if dialog.exec()!=QDialog.Accepted or dialog.plan is None:return False
        command=ReviewedEditCommand(dialog.plan)
        try:c._do(command,command.cursor_after)
        except ValueError as error:QMessageBox.information(viewer,'Edit needs review',str(error));return False
        if dialog.plan.notices:
            viewer._sel_label.setText(f'Edit applied · {len(dialog.plan.notices)} annotation notices (hover for details)')
            viewer._sel_label.setToolTip('\n'.join(dialog.plan.notices))
        c.setFocus();return True
    finally:dialog.timer.stop();dialog.deleteLater()
