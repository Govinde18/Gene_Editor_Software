"""Dedicated annotated-site Gateway and prepared-end TOPO workspaces."""
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QFormLayout,QGroupBox,QLabel,
    QComboBox,QCheckBox,QPushButton,QTextEdit)
from PySide6.QtCore import Signal
from ui.cloning_workflow import arrange_workflow
from ui.cloning_panel import _SeqInput


class GatewayTab(QWidget):
    product_ready=Signal(object,str)

    def __init__(self,core,getter,parent=None):
        super().__init__(parent)
        self.core=core
        layout=QVBoxLayout(self)
        vec=QGroupBox("Donor / destination vector (this file)");form=QFormLayout(vec)
        self._vec_info=QLabel();form.addRow(self._vec_info)
        self._reaction=QComboBox();self._reaction.addItems(["LR","BP"])
        form.addRow("Recombination:",self._reaction)
        help=QLabel("BP: vector attP1/P2 + donor attB1/B2 → attL1/L2.\nLR: vector attR1/R2 + entry attL1/L2 → attB1/B2.\nLoad annotated documents: site 1 forward, site 2 reverse; contiguous sites in this order. Canonical att1/att2 only.")
        help.setWordWrap(True);form.addRow(help)
        self._insert=_SeqInput("Annotated insert / entry clone",core,getter)
        self._insert.start.setEnabled(False);self._insert.end.setEnabled(False);self._insert.orientation.setEnabled(False)
        self._result=QTextEdit();self._result.setReadOnly(True)
        button=QPushButton("Review recombination")
        self._last=None
        arrange_workflow(self,layout,[vec],[self._insert],[self._result],button)
        self.refresh()

    def refresh(self):
        s=self.core.sequence
        self._vec_info.setText(f"{s.name} · {len(s):,} bp · {s.topology}" if s else "Open a vector")

    def _simulate(self):
        from cloning.gateway import plan_gateway
        self._last=None
        try:
            if self.core.sequence is None:raise ValueError("Open an annotated vector")
            source=self._insert._source_sequence
            if source is None or source.seq!=self._insert._raw_sequence():
                raise ValueError("Load an annotated insert document from a file or open document; pasted sequence has no att-site annotations")
            product,report,junctions=plan_gateway(self.core.sequence,source,self._reaction.currentText())
            self._last=(product,report);self._junction_data=junctions
            self._result.setPlainText(report)
        except ValueError as exc:self._result.setPlainText(str(exc))


class TOPOTab(QWidget):
    product_ready=Signal(object,str)

    def __init__(self,core,getter,parent=None):
        super().__init__(parent)
        self.core=core
        layout=QVBoxLayout(self)
        vec=QGroupBox("Prepared linear vector (this file)");form=QFormLayout(vec)
        self._vec_info=QLabel();form.addRow(self._vec_info)
        self._mode=QComboBox();self._mode.addItems(["Blunt","TA","Directional"])
        form.addRow("TOPO method:",self._mode)
        self._activated=QCheckBox("Vector is TOPO activated with compatible ends")
        form.addRow(self._activated)
        help=QLabel("Enter the vector's double-stranded core without single-stranded tails. For TA, exclude the vector T tails and insert A tails; they are added at the modeled junctions. For directional TOPO, exclude vector GTGG tails but include CACC at the insert's forward end. An ordinary linearized plasmid is not automatically TOPO activated.")
        help.setWordWrap(True);form.addRow(help)
        self._insert=_SeqInput("Prepared insert double-stranded core",core,getter)
        params=QGroupBox("Insert end requirements");pf=QFormLayout(params)
        self._end=QComboBox();self._end.addItems(["Blunt","3′ A"])
        self._orientation=QComboBox();self._orientation.addItems(["Forward","Reverse"])
        self._phosphate=QCheckBox("Insert has 5′ phosphates")
        self._labelled=QCheckBox("Insert has blocked or labelled 5′ ends")
        pf.addRow("Prepared ends:",self._end);pf.addRow("Product orientation:",self._orientation)
        pf.addRow(self._phosphate);pf.addRow(self._labelled)
        self._result=QTextEdit();self._result.setReadOnly(True)
        button=QPushButton("Review TOPO product");self._last=None
        arrange_workflow(self,layout,[vec],[self._insert,params],[self._result],button)
        self.refresh()

    def refresh(self):
        s=self.core.sequence
        self._vec_info.setText(f"{s.name} · {len(s):,} bp · {s.topology}" if s else "Open a prepared linear vector")

    def _simulate(self):
        from cloning.topo import plan_topo
        self._last=None
        try:
            if self.core.sequence is None:raise ValueError("Open a prepared linear vector")
            donor=None;source=self._insert._source_sequence
            if source is not None and source.seq==self._insert._raw_sequence():
                from core.sequence_extract import extract_selection
                donor=extract_selection(source,[(self._insert.start.value()-1,self._insert.end.value())],source.name)
                if self._insert.orientation.currentIndex():
                    from core.sequence_orientation import orient_sequence
                    donor=orient_sequence(donor,'reverse_complement')
            product,report,junctions=plan_topo(self.core.sequence,self._insert.sequence(),self._mode.currentText(),
                activated=self._activated.isChecked(),insert_end=self._end.currentText(),
                phosphorylated=self._phosphate.isChecked() or self._recorded_insert_phosphate(),labelled=self._labelled.isChecked(),
                orientation=self._orientation.currentText(),insert_name=self._insert.name.text() or "Insert",donor=donor)
            self._last=(product,report);self._junction_data=junctions;self._result.setPlainText(report)
        except ValueError as exc:self._result.setPlainText(str(exc))

    def _recorded_insert_phosphate(self):
        source=self._insert._source_sequence
        if source is None or source.seq!=self._insert._raw_sequence():return False
        if self._insert.start.value()!=1 or self._insert.end.value()!=len(source):return False
        return any(source.chemistry.get(side+"_phosphate")=="yes" for side in ("left","right"))
