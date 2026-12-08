from PySide6.QtWidgets import (QDialog,QVBoxLayout,QFormLayout,QSpinBox,QComboBox,
    QCheckBox,QLabel,QDialogButtonBox,QPushButton,QColorDialog,QTableWidget,
    QTableWidgetItem,QApplication)
from PySide6.QtGui import QColor


class TranslationOptionsDialog(QDialog):
    def __init__(self,viewer):
        super().__init__(viewer);self.setWindowTitle("Translation Options")
        layout=QVBoxLayout(self);form=QFormLayout()
        self.minimum=QSpinBox();self.minimum.setRange(2,10000);self.minimum.setValue(viewer._orf_minimum//3)
        self.require=QCheckBox("Require a start codon");self.require.setChecked(viewer._orf_require_start)
        self.starts=QComboBox();self.starts.addItems(["ATG only","Genetic-code alternative starts"])
        self.starts.setCurrentIndex(int(viewer._act_alternative_starts.isChecked()))
        self.code=QComboBox()
        from smart_tools.genetic_code import available_genetic_codes
        for value,name in available_genetic_codes():self.code.addItem(f"{value}. {name}",value)
        self.code.setCurrentIndex(self.code.findData(viewer._genetic_code))
        form.addRow("Minimum ORF length (codons, including stop):",self.minimum)
        form.addRow(self.require);form.addRow("Start codons:",self.starts);form.addRow("Genetic code:",self.code)
        layout.addLayout(form)
        text=QLabel("View settings apply to predicted ORFs and whole-sequence frames. Annotated proteins keep their own transl_table qualifier. ORFs end at an in-frame stop; without a required start, linear left-edge fragments are included. Context-dependent translation exceptions remain unavailable.")
        text.setWordWrap(True);layout.addWidget(text)
        bb=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept);bb.rejected.connect(self.reject);layout.addWidget(bb)


class DNAColorDialog(QDialog):
    def __init__(self,parent=None):
        super().__init__(parent);self.setWindowTitle("Set DNA Color")
        layout=QVBoxLayout(self);self.color=QColor("#e3a82b")
        self.swatch=QPushButton("Choose Color…");self.swatch.clicked.connect(self.choose);layout.addWidget(self.swatch)
        self.strand=QComboBox();self.strand.addItems(["Both strands","Top strand","Bottom strand"]);layout.addWidget(self.strand)
        bb=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);bb.accepted.connect(self.accept);bb.rejected.connect(self.reject);layout.addWidget(bb)

    def choose(self):
        color=QColorDialog.getColor(self.color,self,"DNA Color")
        if color.isValid():self.color=color;self.swatch.setStyleSheet(f"background:{color.name()}")


class ORFSummaryDialog(QDialog):
    def __init__(self,orfs,parent=None):
        super().__init__(parent);self.setWindowTitle("ORF Summary");self.resize(750,400)
        self.orfs=orfs;layout=QVBoxLayout(self)
        layout.addWidget(QLabel(f"{len(orfs)} predicted ORFs; computational predictions, not confirmed expression."))
        self.table=QTableWidget(len(orfs),5);self.table.setHorizontalHeaderLabels(["Start","End","Frame","Protein aa","Protein sequence"])
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        for row,orf in enumerate(orfs):
            for col,value in enumerate((orf.start+1,orf.end,f"{orf.strand*orf.frame:+}",len(orf.protein),orf.protein)):
                self.table.setItem(row,col,QTableWidgetItem(str(value)))
        self.table.cellDoubleClicked.connect(lambda row,col:parent.goto(orfs[row].start))
        layout.addWidget(self.table)
        copy=QPushButton("Copy Predicted Proteins as FASTA");copy.clicked.connect(self.copy);layout.addWidget(copy)
        bb=QDialogButtonBox(QDialogButtonBox.Close);bb.rejected.connect(self.reject);layout.addWidget(bb)

    def copy(self):
        QApplication.clipboard().setText("".join(f">ORF_{i+1} bases={orf.start+1}-{orf.end} frame={orf.strand*orf.frame:+}\n{orf.protein}\n" for i,orf in enumerate(self.orfs)))
