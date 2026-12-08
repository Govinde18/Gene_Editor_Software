"""Timed checkpoints and reviewed startup recovery for DNA/protein documents."""
from dataclasses import asdict
import math
import uuid
import weakref
from PySide6.QtCore import QObject,QTimer,QStandardPaths,Qt
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTableWidget,
    QTableWidgetItem,QHeaderView,QAbstractItemView,QPushButton,QMessageBox,QProgressDialog,QApplication)
from core.recovery import RecoveryStore


class RecoveryDialog(QDialog):
    def __init__(self,entries,parent=None,warning=""):
        super().__init__(parent)
        self.entries=entries;self.setWindowTitle("Recover Documents");self.resize(1000,480)
        layout=QVBoxLayout(self)
        label=QLabel("Recovery copies from closed sessions were found. Restored items open as unsaved documents.\n"
                     "Restore up to 20 at once, delete selected copies, or Keep for Later. Original files are preserved."+
                     ("\n"+warning if warning else ""))
        label.setWordWrap(True);layout.addWidget(label)
        self.table=QTableWidget(len(entries),6)
        self.table.setHorizontalHeaderLabels(["Select","Document","Type","Checkpoint (UTC)","Original file","Status"])
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(4,QHeaderView.Stretch)
        checked=0
        for row,entry in enumerate(entries):
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsUserCheckable|Qt.ItemIsEnabled)
            select=not entry.error and checked<20
            check.setCheckState(Qt.Checked if select else Qt.Unchecked);self.table.setItem(row,0,check)
            if select:checked+=1
            for column,value in enumerate((entry.name,entry.kind.upper(),entry.timestamp.replace("T"," ").replace("+00:00",""),entry.source or "Unsaved document",entry.error or "Ready"),1):
                item=QTableWidgetItem(value);item.setToolTip(value);self.table.setItem(row,column,item)
        layout.addWidget(self.table,1)
        buttons=QHBoxLayout();self.delete_button=QPushButton("Delete Selected Copies…")
        self.delete_button.clicked.connect(self._delete);buttons.addWidget(self.delete_button);buttons.addStretch()
        self.restore_button=QPushButton("Restore Selected");self.restore_button.setProperty("primary","true")
        self.restore_button.clicked.connect(self.accept);buttons.addWidget(self.restore_button)
        keep=QPushButton("Keep for Later");keep.clicked.connect(self.reject);buttons.addWidget(keep)
        layout.addLayout(buttons)
        self.table.itemChanged.connect(self._update);self._update()

    def selected(self):
        return [entry for row,entry in enumerate(self.entries) if self.table.item(row,0).checkState()==Qt.Checked]

    def _update(self):
        selected=self.selected();self.delete_button.setEnabled(bool(selected))
        self.restore_button.setEnabled(0<len(selected)<=20 and not any(entry.error for entry in selected))
        self.restore_button.setToolTip("Select up to 20 readable copies to restore.")

    def accept(self):
        if self.restore_button.isEnabled():super().accept()

    def _delete(self):
        if QMessageBox.question(self,"Delete Recovery Copies",
                "Permanently delete the selected recovery copies? Unsaved work in those copies cannot be restored afterwards.",
                QMessageBox.Yes|QMessageBox.No,QMessageBox.No)==QMessageBox.Yes:self.done(2)


class RecoveryManager(QObject):
    def __init__(self,window,root=None):
        super().__init__(window)
        from pathlib import Path
        self.window=window
        directory=root or Path(QStandardPaths.writableLocation(QStandardPaths.AppLocalDataLocation))/"recovery"
        self.store=RecoveryStore(directory);self.ids=weakref.WeakKeyDictionary();self.reviewing=False
        self.timer=QTimer(self);self.timer.setInterval(45_000);self.timer.timeout.connect(self.checkpoint);self.timer.start()

    def write_document(self,widget):
        if getattr(widget,'_trace_document',False):
            if widget._closed_document or not widget.dirty:self.forget(widget);return False
            kind='trace';payload=asdict(widget.trace);source=widget.path;history=[]
        elif hasattr(widget,"core"):
            core=widget.core
            if core.sequence is None:self.forget(widget);return False
            from core.workspace_state import capture_tab
            workspace=capture_tab(widget)
            display_changed=workspace.get('display')!=getattr(widget,'_saved_display_state',workspace.get('display'))
            if not core.dirty and not workspace.get('read_alignment') and not workspace.get('ranges') and not workspace.get('caret') and not display_changed:
                self.forget(widget);return False
            kind="dna";payload=core.sequence.to_dict();source=core.file_path
            payload['workspace']=workspace
            history=[{"kind":h.kind,"description":h.description,"position":h.position,"timestamp":h.timestamp,"undone":h.undone} for h in core.history[-10000:]]
        elif getattr(widget,'_alignment_document',False):
            if widget._closed_document:self.forget(widget);return False
            kind='alignment';payload=widget.snapshot();source=widget.document.path;history=[]
        else:
            doc=widget.document
            if not doc.dirty:self.forget(widget);return False
            kind='rna' if getattr(widget,'_rna_document',False) else "protein";payload=asdict(doc.record);source=doc.path;history=[]
        identifier=self.ids.setdefault(widget,uuid.uuid4().hex)
        self.store.write(identifier,kind,payload,source,history,core.experiment_history if kind=='dna' else None)
        return True

    def forget(self,widget):
        identifier=self.ids.get(widget)
        if identifier:
            try:self.store.remove(identifier);self.ids.pop(widget,None)
            except OSError as error:self.window._status.showMessage(f"Could not remove a recovery copy: {error}",10000)

    def checkpoint(self):
        window=self.window
        live=[window._tabs.widget(index) for index in range(window._tabs.count())]+[w for w in list(window._protein_windows)+list(getattr(window,'_rna_windows',[]))+list(getattr(window,'_alignment_windows',[]))+list(getattr(window,'_trace_windows',[])) if not getattr(w,'_closed_document',False)]
        for widget in list(self.ids):
            if widget not in live:self.forget(widget)
        errors=[]
        for widget in live:
            try:self.write_document(widget)
            except (OSError,ValueError,TypeError) as error:errors.append(str(error))
        if errors:window._status.showMessage("Recovery copy could not be updated: "+errors[0],15000)
        return errors

    def review(self,automatic=False):
        if self.reviewing:return
        self.reviewing=True
        try:
            entries=self.store.discover()
            if not entries:
                if not automatic:QMessageBox.information(self.window,"Recover Documents","No recovery copies from closed sessions were found.")
                return
            if automatic and not any(not entry.error for entry in entries):
                self.window._status.showMessage("Some recovery copies cannot be read. Use File → Recover Documents to review them.",15000);return
            dialog=RecoveryDialog(entries,self.window,self.store.scan_warning)
            result=dialog.exec();selected=dialog.selected();dialog.deleteLater()
            if result==2:
                for entry in selected:self.store.remove_entry(entry)
            elif result==QDialog.Accepted:
                restored=0;errors=[]
                progress=QProgressDialog("Restoring selected recovery copies…","Stop",0,len(selected),self.window)
                progress.setWindowModality(Qt.WindowModal);progress.setMinimumDuration(500)
                for index,entry in enumerate(selected):
                    progress.setValue(index);QApplication.processEvents()
                    if progress.wasCanceled():break
                    try:
                        record,data=self.store.read(entry)
                        if data["kind"]=="protein":widget=self.window._show_protein(record)
                        elif data['kind']=='rna':widget=self.window._show_rna(record)
                        elif data['kind']=='alignment':widget=self.window._show_alignment(record)
                        elif data['kind']=='trace':widget=self.window._show_trace(record=record,recovered=True)
                        else:
                            if data.get('construct_history'):
                                from core.experiment_history import validate_history
                                record._saved_provenance=validate_history(data['construct_history'])
                            widget=self.window.new_tab(sequence=record,description="Recovered unsaved document",import_primers=False)
                            from core.commands import HistoryEntry
                            historical=[]
                            for item in data.get("history",[])[-10000:]:
                                if (isinstance(item,dict) and isinstance(item.get("kind"),str) and isinstance(item.get("description"),str)
                                        and type(item.get("position")) is int and isinstance(item.get("timestamp"),(int,float))
                                        and math.isfinite(item["timestamp"])):
                                    historical.append(HistoryEntry(kind=item["kind"],description=item["description"],position=item["position"],
                                        timestamp=item["timestamp"],undone=bool(item.get("undone",False))))
                            widget.core.history=historical+widget.core.history;widget.core.emit("history_changed")
                        # Keep the old copy until the restored document has its own checkpoint.
                        if self.write_document(widget):self.store.remove_entry(entry)
                        restored+=1
                    except (OSError,ValueError,TypeError,KeyError,AttributeError) as error:errors.append(str(error))
                progress.close();progress.deleteLater()
                self.window._status.showMessage(f"Restored {restored} documents"+("; some copies were kept: "+errors[0] if errors else ""),15000)
        except OSError as error:QMessageBox.warning(self.window,"Recover Documents",str(error))
        finally:
            self.store.release_review();self.reviewing=False

    def finish(self):
        self.timer.stop();self.store.close(clean=True)
