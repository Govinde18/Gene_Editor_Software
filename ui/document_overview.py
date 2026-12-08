"""Open-document metadata and staged, per-document undoable library annotation."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QLineEdit,QPlainTextEdit,QProgressBar
from PySide6.QtGui import QShortcut,QKeySequence
from core.compatibility import content_fingerprint
from core.features import Feature
from ui.analysis_job import AnalysisJob


class DocumentOverview(QDialog):
    def __init__(self,window):
        super().__init__(window);self.window=window;self.sources=[];self.selected=[];self.fingerprints=[];self.results=None;self.rows=[];self._recommended=set();self.setWindowTitle('Open Document Overview');self.resize(1100,720)
        layout=QVBoxLayout(self);note=QLabel('Choose up to 20 DNA documents, find common features, then review and check the annotations to add. Each document keeps its own Undo step.');note.setWordWrap(True);layout.addWidget(note)
        self.table=QTableWidget(0,8);self.table.setHorizontalHeaderLabels(['Use','Document','Bases','Topology','Features','Primers','State','File']);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.table.horizontalHeader().setSectionResizeMode(7,QHeaderView.Stretch);self.table.setEditTriggers(QTableWidget.NoEditTriggers);layout.addWidget(self.table)
        self.table.horizontalHeader().setSectionResizeMode(1,QHeaderView.Stretch)
        self.table.setMaximumHeight(210)
        filters=QHBoxLayout();self.result_filter=QLineEdit();self.result_filter.setPlaceholderText('Filter documents, features or coordinates…');self.result_filter.setClearButtonEnabled(True);self.result_count=QLabel('0 matches');filters.addWidget(self.result_filter,1);filters.addWidget(self.result_count);layout.addLayout(filters)
        QShortcut(QKeySequence.Find,self,activated=self.result_filter.setFocus)
        self.matches=QTableWidget(0,4);self.matches.setHorizontalHeaderLabels(['Add','Document','Feature','Region']);self.matches.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);self.matches.setEditTriggers(QTableWidget.NoEditTriggers);self.matches.setSelectionBehavior(QTableWidget.SelectRows);self.matches.setSelectionMode(QTableWidget.SingleSelection);self.matches.setWordWrap(False);layout.addWidget(self.matches,1)
        self.matches.horizontalHeader().setSectionResizeMode(0,QHeaderView.Fixed);self.matches.setColumnWidth(0,40)
        self.details=QPlainTextEdit();self.details.setReadOnly(True);self.details.setMaximumHeight(140);self.details.setPlaceholderText('Select a proposed annotation to inspect its match and source.');layout.addWidget(self.details)
        scope=QHBoxLayout();self.checked_scope=QLabel('0 checked');scope.addWidget(self.checked_scope,1);self.check_button=QPushButton('Check Recommended');self.uncheck_button=QPushButton('Uncheck Visible');self.details_button=QPushButton('Details…');scope.addWidget(self.check_button);scope.addWidget(self.uncheck_button);scope.addWidget(self.details_button);layout.addLayout(scope)
        self.status=QLabel('Refresh to review current open documents.');self.status.setWordWrap(True);layout.addWidget(self.status)
        row=QHBoxLayout();self.refresh_button=QPushButton('Refresh Documents');self.refresh_button.clicked.connect(self.refresh);row.addWidget(self.refresh_button)
        self.detect_button=QPushButton('Find Common Features');self.detect_button.clicked.connect(self.detect);row.addWidget(self.detect_button)
        self.apply_button=QPushButton('Add Checked Annotations');self.apply_button.setProperty('primary',True);self.apply_button.setEnabled(False);self.apply_button.clicked.connect(self.apply)
        self.cancel_button=QPushButton('Cancel Search');self.cancel_button.setEnabled(False);self.cancel_button.clicked.connect(self.cancel);row.addWidget(self.cancel_button);row.addStretch();row.addWidget(self.apply_button);self.close_button=QPushButton('Close');self.close_button.clicked.connect(self.reject);row.addWidget(self.close_button);layout.addLayout(row)
        self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();layout.insertWidget(layout.count()-1,self.progress)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.status.setText);self.job.busy_changed.connect(self.busy);self.finished.connect(self.invalidate);self.table.itemChanged.connect(self.invalidate)
        self.result_filter.textChanged.connect(self.filter_results);self.matches.itemChanged.connect(self.update_checks);self.matches.currentCellChanged.connect(self.show_details);self.matches.cellDoubleClicked.connect(lambda *_:self.open_details());self.details_button.clicked.connect(self.open_details);self.check_button.clicked.connect(lambda:self.check_visible(True));self.uncheck_button.clicked.connect(lambda:self.check_visible(False));self.refresh()
    def invalidate(self,*_):
        self.job.cancel();self.results=None;self.rows=[];self._recommended=set();self.matches.setRowCount(0);self.details.clear();self.details_button.setEnabled(False);self.filter_results()

    def busy(self,active):
        self.progress.setVisible(active);self.cancel_button.setEnabled(active);self.detect_button.setEnabled(not active);self.refresh_button.setEnabled(not active)

    def cancel(self):self.invalidate();self.status.setText('Feature search cancelled. No annotations were added.')

    def source_matches(self):
        return bool(self.selected) and len(self.selected)==len(self.fingerprints) and all(self.window._tabs.indexOf(tab)>=0 and tab.core.sequence is not None and content_fingerprint(tab.core.sequence)==fingerprint for tab,fingerprint in zip(self.selected,self.fingerprints))

    def ensure_current(self):
        if self.source_matches():return True
        self.invalidate();self.status.setText('A source document changed or closed. Refresh and find features again.');return False
    def refresh(self):
        self.invalidate();self.sources=[self.window._tabs.widget(i) for i in range(self.window._tabs.count()) if self.window._tabs.widget(i).core.sequence is not None]
        self.table.blockSignals(True);self.table.setRowCount(len(self.sources))
        for row,tab in enumerate(self.sources):
            core=tab.core;s=core.sequence;check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);check.setCheckState(Qt.Checked if row<20 else Qt.Unchecked);self.table.setItem(row,0,check)
            state='Unsaved' if not core.file_path else 'Modified' if core.dirty else 'Saved'
            for column,value in enumerate((s.name,str(len(s)),s.topology,str(len(s.features)),str(len(s.primers)),state,core.file_path or 'Unsaved document'),1):
                item=QTableWidgetItem(value);item.setToolTip(value);self.table.setItem(row,column,item)
        self.table.blockSignals(False)
        self.table.setFixedHeight(min(210,self.table.horizontalHeader().height()+len(self.sources)*self.table.verticalHeader().defaultSectionSize()+4))
    def detect(self):
        self.invalidate();self.selected=[tab for row,tab in enumerate(self.sources) if self.table.item(row,0).checkState()==Qt.Checked]
        if not 1<=len(self.selected)<=20:self.status.setText('Select 1–20 open DNA documents.');return
        try:
            from core.feature_sources import available_library
            library,report=available_library()
            self.fingerprints=[content_fingerprint(t.core.sequence) for t in self.selected]
            documents=[{k:v for k,v in t.core.sequence.to_dict().items() if k in ('name','seq','topology','features','primers')} for t in self.selected]
            if sum(len(s['seq']) for s in documents)>2_000_000:raise ValueError('Limit the selected DNA to 2 million total bases')
            self.job.start('bulk_annotation',documents=documents,templates=library.templates,protein=True);self.status.setText(f'Finding common features with {len(library.templates):,} available templates. Review results before adding.')
        except (ValueError,OSError) as exc:self.status.setText(str(exc))
    def completed(self,result):
        if not self.ensure_current():return
        if len(result.get('documents',[]))!=len(self.selected):self.invalidate();self.status.setText('The search returned an incomplete document list. Find features again.');return
        from core.feature_library import feature_key
        from core.feature_proposals import recommend_proposals
        self.results=result;self.rows=[];self._recommended=set()
        for i,document in enumerate(result['documents']):
            features=[Feature.from_dict(f) for f in document['features']];existing={feature_key(f)[1:] for f in self.selected[i].core.sequence.features};alternatives,_=recommend_proposals(features,existing)
            for j,(f,data) in enumerate(zip(features,document['features'])):
                row=len(self.rows);self.rows.append((i,data));q=f.qualifiers
                exact=q.get('gge_match_method')=='exact_protein' or q.get('gge_match_method')=='exact_dna' and float(q.get('gge_match_identity',0))==float(q.get('gge_match_coverage',0))==1
                if exact and j not in alternatives and q.get('gge_match_short_motif')!='true' and feature_key(f)[1:] not in existing:self._recommended.add(row)
        self.matches.blockSignals(True);self.matches.setRowCount(len(self.rows))
        for row,(i,f) in enumerate(self.rows):
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);check.setCheckState(Qt.Unchecked);self.matches.setItem(row,0,check)
            region=', '.join(f'{a+1}–{b}' for a,b in f.get('parts') or [(f['start'],f['end'])])+f" ({f['strand']:+})"
            for column,value in enumerate((result['documents'][i]['name'],f['name'],region),1):
                item=QTableWidgetItem(value);item.setToolTip(value);self.matches.setItem(row,column,item)
        self.matches.blockSignals(False);self.filter_results();self.status.setText(f'{len(self.rows):,} proposed matches. Check the annotations to add; short motifs and alternative definitions need individual review.')

    def filter_results(self,*_):
        terms=self.result_filter.text().casefold().split();visible=[]
        for row,(i,f) in enumerate(self.rows):
            text=' '.join(self.matches.item(row,c).text() for c in (1,2,3))+' '+f.get('type','');show=all(term in text.casefold() for term in terms);self.matches.setRowHidden(row,not show)
            if show:visible.append(row)
        self.result_count.setText(f'{len(visible):,} of {len(self.rows):,} matches')
        if self.matches.currentRow() not in visible:self.matches.setCurrentCell(visible[0] if visible else -1,1)
        self.show_details();self.update_checks()

    def update_checks(self,*_):
        checked=[i for i in range(len(self.rows)) if self.matches.item(i,0) is not None and self.matches.item(i,0).checkState()==Qt.Checked];hidden=sum(self.matches.isRowHidden(i) for i in checked)
        self.checked_scope.setText(f'{len(checked):,} checked'+(f' · {hidden:,} hidden by filter' if hidden else ''))
        self.apply_button.setEnabled(self.results is not None and bool(checked));self.apply_button.setText(f'Add {len(checked):,} Annotations' if checked else 'Add Checked Annotations');self.apply_button.setToolTip('Add all checked annotations, including checked rows hidden by the filter.')
        self.check_button.setEnabled(any(i in self._recommended and not self.matches.isRowHidden(i) for i in range(len(self.rows))));self.uncheck_button.setEnabled(any(not self.matches.isRowHidden(i) for i in checked))

    def check_visible(self,checked):
        if self.results is None or not self.ensure_current():return
        self.matches.blockSignals(True)
        for i in range(len(self.rows)):
            if not self.matches.isRowHidden(i) and (not checked or i in self._recommended):self.matches.item(i,0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.matches.blockSignals(False);self.update_checks()

    def show_details(self,*_):
        row=self.matches.currentRow();valid=0<=row<len(self.rows) and not self.matches.isRowHidden(row);self.details_button.setEnabled(valid)
        if not valid:self.details.clear();return
        if not self.ensure_current():return
        i,data=self.rows[row];q=data.get('qualifiers',{});lines=[self.results['documents'][i]['name']+' · '+data['name'],self.matches.item(row,3).text(),data.get('type',''),data.get('notes','')]
        labels={'gge_match_method':'Match method','gge_match_identity':'DNA identity','gge_match_coverage':'Template coverage','citation':'Citation','source_accession':'Source accession','gge_library_file':'Reference library'}
        methods={'exact_dna':'Exact DNA','exact_protein':'Exact protein','iupac_dna':'IUPAC-compatible DNA','local_dna_alignment':'Similar DNA'}
        for key,label in labels.items():
            if q.get(key):
                value=methods.get(q[key],q[key]) if key=='gge_match_method' else f'{float(q[key]):.1%}' if key in ('gge_match_identity','gge_match_coverage') else q[key]
                lines.append(label+': '+str(value))
        self.details.setPlainText('\n'.join(lines))

    def open_details(self):
        row=self.matches.currentRow()
        if self.results is None or not 0<=row<len(self.rows) or self.matches.isRowHidden(row) or not self.ensure_current():return
        from ui.annotation_inspector import AnnotationInspector
        i,data=self.rows[row];model=self.selected[i].core.sequence.clone();feature=Feature.from_dict(data);model.features.append(feature);inspector=AnnotationInspector.for_feature(model,feature,self)
        try:inspector.exec()
        finally:inspector.deleteLater()
    def apply(self):
        if self.results is None:return
        if not self.ensure_current():return
        total=0
        for i,tab in enumerate(self.selected):
            features=[Feature.from_dict(f) for row,(index,f) in enumerate(self.rows) if index==i and self.matches.item(row,0).checkState()==Qt.Checked]
            if features:
                total+=tab.core.add_features(features)
        self.refresh();self.status.setText(f'Added {total} annotations. Undo is available separately in each affected document.')
