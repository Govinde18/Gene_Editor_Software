"""Central library UI with explicit import, annotation and deletion."""
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QFileDialog,QMessageBox,QFormLayout,QDialogButtonBox)
from PySide6.QtCore import Qt,QStandardPaths
from pathlib import Path
from core.primer_database import PrimerDatabase
import sqlite3


class PrimerDatabaseDialog(QDialog):
    def __init__(self,window,path=None):
        super().__init__(window);self.window=window;self.setWindowTitle('Primer Database');self.resize(1050,650)
        self.database=PrimerDatabase(path or Path(QStandardPaths.writableLocation(QStandardPaths.AppDataLocation))/'primer-library.sqlite');self._site_review=None;self._saved_review=None
        layout=QVBoxLayout(self);layout.addWidget(QLabel('Shared primers across documents. Full-length or 3′-anchored sites are reviewed before adding them; primer sequences are never uploaded.'))
        row=QHBoxLayout();self.search=QLineEdit();self.search.setPlaceholderText('Search names, sequence, labels or notes…');row.addWidget(self.search,1)
        for label,slot in [('Add…',self.add),('Edit Selected…',self.edit_selected),('Import CSV…',self.import_csv),('Export Visible…',self.export_csv),('Collect Current Primers',self.collect)]:
            b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row);self.table=QTableWidget(0,5);self.table.setHorizontalHeaderLabels(['Name','Sequence (5′→3′)','Labels','Stock','Notes']);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.table.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch);layout.addWidget(self.table,1)
        row=QHBoxLayout()
        for label,slot in [('Annotate Selected on Current DNA',self.annotate),('View Last Annotation Review',self.view_saved_review),('Delete Selected…',self.remove)]:
            b=QPushButton(label);b.clicked.connect(slot);row.addWidget(b)
        layout.addLayout(row);self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        self.search.textChanged.connect(self.refresh);self.finished.connect(self.finish);self.refresh()
    def finish(self,*_):
        if self._site_review is not None:self._site_review.reject()
        if self._saved_review is not None:self._saved_review.reject()
        self.database.close()
    def refresh(self,*_):
        try:self.entries=self.database.search(self.search.text())
        except sqlite3.Error as exc:self.entries=[];self.table.setRowCount(0);self.status.setText('Cannot read the primer library: '+str(exc));return
        self.table.setRowCount(len(self.entries))
        for row,e in enumerate(self.entries):
            for col,value in enumerate((e['name'],e['sequence'],'; '.join(e['labels']),e['stock'],e['notes'])):self.table.setItem(row,col,QTableWidgetItem(value))
        self.status.setText(f'{len(self.entries)} visible entries (maximum 500); refine your search for larger libraries.')
    def selected(self):return [self.entries[i.row()] for i in self.table.selectionModel().selectedRows()]
    def edit_selected(self):
        selected=self.selected()
        if len(selected)!=1:self.status.setText('Select one library primer to edit.');return
        self.add(selected[0])
    def add(self,entry=None):
        entry=entry if isinstance(entry,dict) else {}
        d=QDialog(self);d.setWindowTitle('Edit Library Primer' if entry else 'Add Library Primer');f=QFormLayout(d);fields={}
        for key,label in [('name','Name'),('sequence','Sequence 5′→3′'),('labels','Labels separated by ;'),('stock','Stock / location'),('notes','Notes')]:
            value=entry.get(key,'');fields[key]=QLineEdit('; '.join(value) if isinstance(value,list) else value);f.addRow(label,fields[key])
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.accepted.connect(d.accept);buttons.rejected.connect(d.reject);f.addRow(buttons)
        if d.exec()==QDialog.Accepted:
            try:
                data={k:v.text() for k,v in fields.items()}
                if entry:self.database.update_entry(entry['id'],data)
                else:self.database.save_many([data])
                self.refresh()
            except (ValueError,OSError,sqlite3.Error) as exc:self.status.setText(str(exc))
    def import_csv(self):
        p,_=QFileDialog.getOpenFileName(self,'Import primer library','','CSV (*.csv)')
        if p:
            try:n=self.database.import_csv(p);self.refresh();self.status.setText(f'Imported {n} primer entries.')
            except (ValueError,OSError,sqlite3.Error) as exc:self.status.setText(str(exc))
    def export_csv(self):
        p,_=QFileDialog.getSaveFileName(self,'Export visible primers','primers.csv','CSV (*.csv)')
        if p:
            try:self.database.export_csv(p,self.entries)
            except (ValueError,OSError,sqlite3.Error) as exc:self.status.setText(str(exc))
    def collect(self):
        seq=self.window.core.sequence
        if seq:
            try:self.database.save_many([dict(name=p.name,sequence=p.sequence,notes=p.description,labels=[]) for p in seq.primers]);self.refresh()
            except (ValueError,OSError,sqlite3.Error) as exc:self.status.setText(str(exc))
    def annotate(self):
        from ui.primer_site_review import PrimerSiteReview
        if self._site_review is not None:self._site_review.show();self._site_review.raise_();return
        tab=self.window.current_tab();core=tab.core;entries=self.selected()
        if core.sequence is None:self.status.setText('Open a DNA document to review primer sites.');return
        if not 1<=len(entries)<=100:self.status.setText('Select 1–100 library primers to preview.');return
        def target_current():
            from shiboken6 import isValid
            return isValid(self.window) and isValid(tab) and self.window._tabs.indexOf(tab)>=0 and self.window.current_tab() is tab
        review=PrimerSiteReview(core,entries,self,target_current);self._site_review=review
        def navigate(primer):
            from ui.main_window import NAV_SEQ
            if not target_current():return
            n=len(core.sequence);parts=[[primer.start,min(primer.end,n)]]
            if primer.end>n:parts.append([0,primer.end-n])
            tab.set_nav(NAV_SEQ);tab.seq_viewer.canvas()._select_parts(parts)
        review.position_requested.connect(navigate);review.applied.connect(lambda count:self.status.setText(f'Added {count} reviewed primer sites. Undo is available in the target document.'))
        review.finished.connect(lambda *_:setattr(self,'_site_review',None));review.finished.connect(review.deleteLater);review.show();review.run()
    def view_saved_review(self):
        from ui.saved_primer_review import SavedPrimerReview
        tab=self.window.current_tab();core=tab.core
        if core.sequence is None or not core.sequence.file_metadata.get('primer_library_review'):
            self.status.setText('This DNA document has no saved primer annotation review. Add checked sites from a library review first.');return
        if self._saved_review is not None:
            if self._saved_review.core is core and self._saved_review.review==core.sequence.file_metadata['primer_library_review']:
                self._saved_review.refresh_status();self._saved_review.show();self._saved_review.raise_();return
            self._saved_review.reject()
        def target_current():
            from shiboken6 import isValid
            return isValid(self.window) and isValid(tab) and self.window._tabs.indexOf(tab)>=0 and self.window.current_tab() is tab
        try:review=SavedPrimerReview(core,self,target_current)
        except ValueError as error:self.status.setText(str(error));return
        self._saved_review=review
        def navigate(primer):
            from ui.main_window import NAV_SEQ
            if not target_current():return
            n=len(core.sequence);parts=[[primer.start,min(primer.end,n)]]
            if primer.end>n:parts.append([0,primer.end-n])
            tab.set_nav(NAV_SEQ);tab.seq_viewer.canvas()._select_parts(parts)
        review.position_requested.connect(navigate);review.finished.connect(lambda *_:setattr(self,'_saved_review',None));review.finished.connect(review.deleteLater);review.show()
    def remove(self):
        selected=self.selected()
        if selected and QMessageBox.question(self,'Delete Library Primers',f'Delete {len(selected)} library entries?',QMessageBox.Yes|QMessageBox.No)==QMessageBox.Yes:
            try:self.database.remove([e['id'] for e in selected]);self.refresh()
            except sqlite3.Error as exc:self.status.setText(str(exc))
