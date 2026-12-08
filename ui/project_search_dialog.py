"""Modeless saved-file search with bounded results and explicit skipped inputs."""
from pathlib import Path
import csv
import io
import json
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLineEdit,QPushButton,
    QComboBox,QCheckBox,QLabel,QProgressBar,QTableWidget,QTableWidgetItem,
    QHeaderView,QAbstractItemView,QPlainTextEdit,QFileDialog,QMessageBox)
from PySide6.QtCore import Qt,Signal,QTimer
from ui.analysis_job import AnalysisJob
from core.protein import _atomic_text


class ProjectSearchDialog(QDialog):
    hit_requested=Signal(object)
    def __init__(self,folder="",parent=None):
        super().__init__(parent)
        self.setAttribute(Qt.WA_DeleteOnClose);self.setWindowTitle("Search Project");self.resize(1050,650)
        self.result=None;layout=QVBoxLayout(self)
        intro=QLabel("Search saved DNA/RNA/protein documents and optional open buffers. Indexed searches reuse unchanged parsed records; sources are fingerprinted before reuse.\nLinks and generated folders are skipped. Open-buffer results are verified again before navigation.")
        intro.setWordWrap(True);layout.addWidget(intro)
        folder_row=QHBoxLayout();self.folder=QLineEdit(folder);self.folder.setPlaceholderText("Project folder…")
        folder_row.addWidget(self.folder,1);browse=QPushButton("Browse…");browse.clicked.connect(self.choose_folder);folder_row.addWidget(browse)
        self.recursive=QCheckBox("Include subfolders");self.recursive.setChecked(True);folder_row.addWidget(self.recursive);layout.addLayout(folder_row)
        options=QHBoxLayout();self.indexed=QCheckBox('Use persistent project index');self.indexed.setChecked(True);options.addWidget(self.indexed)
        self.include_buffers=QCheckBox('Include open / unsaved documents');self.include_buffers.setChecked(True);options.addWidget(self.include_buffers);options.addStretch();layout.addLayout(options)
        self.buffers_provider=None
        self.auto_refresh=QCheckBox('Auto-refresh every 10 seconds');options.addWidget(self.auto_refresh)
        self._refresh_timer=QTimer(self);self._refresh_timer.setInterval(10000);self._refresh_timer.timeout.connect(self.refresh_if_idle)
        self.auto_refresh.toggled.connect(lambda enabled:self._refresh_timer.start() if enabled else self._refresh_timer.stop())
        self.indexed.toggled.connect(self.invalidate);self.include_buffers.toggled.connect(self.invalidate)
        row=QHBoxLayout();self.mode=QComboBox()
        for title,value in (("DNA Pattern","dna"),("Protein Pattern","protein"),("Feature Name","features"),("Primer Name","primers"),("Document Name","documents")):
            self.mode.addItem(title,value)
        row.addWidget(self.mode);self.query=QLineEdit();self.query.setPlaceholderText("Search text or sequence pattern…");row.addWidget(self.query,1)
        self.mode.addItem('RNA Pattern','rna')
        self.run_button=QPushButton("Search");self.run_button.clicked.connect(self.run);row.addWidget(self.run_button)
        self.cancel_button=QPushButton("Cancel");self.cancel_button.setEnabled(False);self.cancel_button.clicked.connect(self.cancel);row.addWidget(self.cancel_button)
        layout.addLayout(row)
        self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();layout.addWidget(self.progress)
        self.summary=QLabel("Choose a folder and enter a search. DNA patterns support IUPAC and both strands.")
        self.summary.setWordWrap(True);layout.addWidget(self.summary)
        self.table=QTableWidget(0,5);self.table.setHorizontalHeaderLabels(["File","Record","Match","Region (1-based)","Strand"])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers);self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setMaximumSectionSize(350);self.table.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        self.table.cellDoubleClicked.connect(lambda row,column:self.open_row(row));layout.addWidget(self.table,1)
        self.errors=QPlainTextEdit();self.errors.setReadOnly(True);self.errors.setMaximumHeight(100);self.errors.hide();layout.addWidget(self.errors)
        buttons=QHBoxLayout();self.open_button=QPushButton("Open Selected Result");self.open_button.clicked.connect(lambda:self.open_row(self.table.currentRow()))
        self.export_button=QPushButton("Export Results…");self.export_button.clicked.connect(self.export)
        buttons.addWidget(self.open_button);buttons.addWidget(self.export_button);buttons.addStretch();layout.addLayout(buttons)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.summary.setText);self.job.busy_changed.connect(self.busy)
        self.folder.textChanged.connect(self.invalidate);self.query.textChanged.connect(self.invalidate)
        self.mode.currentIndexChanged.connect(self.invalidate);self.recursive.toggled.connect(self.invalidate)
        self.query.returnPressed.connect(self.run)
        self.table.itemSelectionChanged.connect(lambda:self.open_button.setEnabled(self.table.currentRow()>=0))
        self.invalidate()

    def choose_folder(self):
        folder=QFileDialog.getExistingDirectory(self,"Choose Project Folder",self.folder.text())
        if folder:self.folder.setText(folder)

    def invalidate(self,*_):
        self.job.cancel();self.result=None;self.table.setRowCount(0);self.errors.clear();self.errors.hide()
        self.open_button.setEnabled(False);self.export_button.setEnabled(False)
        self.summary.setText("Search saved files using the current folder, mode and query.")

    def run(self):
        self.invalidate()
        if not self.folder.text().strip() or not self.query.text().strip():self.summary.setText("Choose a folder and enter a search.");return
        self.summary.setText("Searching saved project files in a local background process…")
        import hashlib
        from PySide6.QtCore import QStandardPaths
        folder=self.folder.text().strip()
        index_path=None
        if self.indexed.isChecked():
            cache=Path(QStandardPaths.writableLocation(QStandardPaths.CacheLocation))/'project-indexes'
            index_path=str(cache/(hashlib.sha256(str(Path(folder).resolve()).encode()).hexdigest()+'.sqlite'))
        try:overlays=self.buffers_provider() if self.include_buffers.isChecked() and self.buffers_provider else []
        except ValueError as exc:self.summary.setText(str(exc));return
        self.job.start('indexed_project_search',folder=folder,query=self.query.text(),mode=self.mode.currentData(),recursive=self.recursive.isChecked(),index_path=index_path,overlays=overlays)

    def busy(self,active):
        self.progress.setVisible(active);self.run_button.setEnabled(not active);self.cancel_button.setEnabled(active)

    def cancel(self):
        self.auto_refresh.setChecked(False);self.job.cancel();self.summary.setText("Search cancelled.")

    def refresh_if_idle(self):
        if self.isVisible() and self.job.process is None and self.folder.text().strip() and self.query.text().strip():self.run()

    @staticmethod
    def region(hit):
        text="; ".join(f"{a+1}–{b}" for a,b in hit["ranges"])
        return text or ("No binding region" if hit["mode"]=="primers" else "Document")

    def completed(self,result):
        self.result=result;self.table.setSortingEnabled(False);self.table.setRowCount(len(result["hits"]))
        for row,hit in enumerate(result["hits"]):
            relative=('[Open buffer] '+hit['record_name']) if hit.get('source')=='buffer' else str(Path(hit["path"]).relative_to(Path(result["root"])))
            values=(relative,hit["record_name"],hit["label"],self.region(hit),"+" if hit["strand"]>0 else "−" if hit["strand"]<0 else "—")
            for column,value in enumerate(values):
                item=QTableWidgetItem(value);item.setToolTip(value)
                if column==0:item.setData(Qt.UserRole,row)
                self.table.setItem(row,column,item)
        self.table.setSortingEnabled(True)
        qualifier="Complete" if result["complete"] else "Partial search"
        self.summary.setText(f"{qualifier} · Results: {len(result['hits'])} · Files examined: {result['files']} · Records: {result['records']} · Skipped inputs: {result['skipped']}"+
            (" · Stopped at "+result["limit_reason"]+"; refine the search." if result["truncated"] else ""))
        if 'index_reused' in result:self.summary.setText(self.summary.text()+f" · Cached files reused: {result['index_reused']}")
        if result["errors"]:
            self.errors.setPlainText("Skipped inputs (first 50):\n"+"\n".join(f"{entry['path']}: {entry['error']}" for entry in result["errors"]));self.errors.show()
        self.export_button.setEnabled(True)

    def open_row(self,row):
        if self.result is None or row<0:return
        item=self.table.item(row,0)
        if item is not None:self.hit_requested.emit(self.result["hits"][item.data(Qt.UserRole)])

    def export(self):
        if self.result is None:return
        path,format=QFileDialog.getSaveFileName(self,"Export Project Search","project_search.csv","CSV (*.csv);;JSON Report (*.json)")
        if not path:return
        if "JSON" in format:text=json.dumps(self.result,ensure_ascii=False,indent=2)
        else:
            output=io.StringIO(newline="");writer=csv.writer(output)
            writer.writerow(["file","record","kind","match","region_1based","strand"])
            def cell(text):return "'"+text if text.startswith(("=","+","-","@")) else text
            for hit in self.result["hits"]:writer.writerow([cell(hit["path"]),cell(hit["record_name"]),hit["kind"],cell(hit["label"]),self.region(hit),hit["strand"]])
            text=output.getvalue()
        try:_atomic_text(path,text)
        except OSError as error:QMessageBox.warning(self,"Export Search",str(error))

    def closeEvent(self,event):
        self._closed=True;self._refresh_timer.stop();self.job.cancel();super().closeEvent(event)
