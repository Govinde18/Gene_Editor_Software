"""Create, share and search a user-owned library of exact DNA annotations."""
from PySide6.QtWidgets import (QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPushButton,
    QTableWidget,QTableWidgetItem,QHeaderView,QFileDialog,QMessageBox,QTabWidget,QWidget,QProgressBar,QCheckBox,QDoubleSpinBox,QSplitter,QTextEdit,QLineEdit,QComboBox,QToolButton)
from PySide6.QtCore import Qt,Signal,QTimer
from PySide6.QtGui import QShortcut,QKeySequence
from core.compatibility import content_fingerprint
from core.feature_library import FeatureLibrary,template_from_feature,feature_key
from core.features import Feature
from ui.analysis_job import AnalysisJob


class _ResultFilter(QLineEdit):
    step_requested=Signal(int)

    def keyPressEvent(self,event):
        if event.key() in (Qt.Key_Return,Qt.Key_Enter):
            self.step_requested.emit(-1 if event.modifiers()&Qt.ShiftModifier else 1);event.accept();return
        super().keyPressEvent(event)


class _ProposalLabel(QLabel):
    """Keep wrapped review text visible when its splitter changes width."""
    def setText(self,text):
        super().setText(text)
        self._fit_height()

    def resizeEvent(self,event):
        super().resizeEvent(event)
        self._fit_height()

    def _fit_height(self):
        self.setMinimumHeight(max(self.fontMetrics().height(),self.heightForWidth(self.width())))


class FeatureLibraryDialog(QDialog):
    position_requested=Signal(int)

    def __init__(self,core,library=None,parent=None,auto_detect=False):
        super().__init__(parent)
        from core.common_features import default_library
        from core.feature_sources import available_library
        self.local_report=None;self.local_error=''
        try:self.library,self.local_report=available_library() if library is None else (library,None)
        except (OSError,ValueError) as error:self.library=default_library();self.local_error=str(error)
        self.core=core
        self._detection_source=None;self._closed=False
        self.results=[];self.path="";self._existing_annotations={};self._previewed_feature=None
        self._alternative_rows=set();self._alternative_notes={}
        self.setWindowTitle("Detect Common Features");self.resize(1180,760)
        layout=QVBoxLayout(self)
        intro=QLabel('Find familiar features in this DNA. Review the matches, then add the checked annotations.')
        intro.setWordWrap(True);layout.addWidget(intro)
        self.library_source_label=QLabel();self.library_source_label.setWordWrap(True);layout.addWidget(self.library_source_label)
        self.options_button=QToolButton();self.options_button.setText('Search Options');self.options_button.setCheckable(True);self.options_button.setToolButtonStyle(Qt.ToolButtonTextBesideIcon);self.options_button.setArrowType(Qt.RightArrow)
        layout.addWidget(self.options_button,0,Qt.AlignLeft)
        self.search_options=QWidget();options_layout=QVBoxLayout(self.search_options);options_layout.setContentsMargins(8,0,0,0)
        self.options_button.toggled.connect(self.set_options_expanded)
        row=QHBoxLayout()
        for label,slot in [("Open Library…",self.load),("Save Library…",self.save),("Add Document Features",self.import_features)]:
            button=QPushButton(label);button.clicked.connect(slot);row.addWidget(button)
        self.review_coding_button=QPushButton('Review Existing Coding Order…');self.review_coding_button.clicked.connect(self.review_existing_coding_orders);row.addWidget(self.review_coding_button)
        self.path_label=QLabel(f"{len(self.library.templates)} templates loaded");row.addWidget(self.path_label,1);library_tools=row
        source_tools=QHBoxLayout();starter=QPushButton("Add Reviewed Starter Motifs");starter.clicked.connect(self.add_starter);source_tools.addWidget(starter)
        published=QPushButton('Add Public Vector Features');published.clicked.connect(self.add_published);source_tools.addWidget(published);source_tools.addStretch()
        row=QHBoxLayout()
        self.similarity=QCheckBox("Include similarity / partial matches");row.addWidget(self.similarity)
        self.similarity.setToolTip('DNA identity and template coverage thresholds apply to approximate matches. Large searches use exact DNA seeds and can miss highly diverged or short fragments. No hit does not prove absence.')
        self.identity=QDoubleSpinBox();self.identity.setRange(80,100);self.identity.setValue(95);self.identity.setSuffix("% identity")
        self.coverage=QDoubleSpinBox();self.coverage.setRange(50,100);self.coverage.setValue(80);self.coverage.setSuffix("% coverage")
        row.addWidget(self.identity);row.addWidget(self.coverage);options_layout.addLayout(row)
        self.protein=QCheckBox('Detect exact protein matches for coding features');self.protein.setChecked(True)
        self.protein.setToolTip('Recognize complete proteins despite synonymous codon changes, across both strands and circular origins. Requires a consistent ATG coding template of at least 30 amino acids, without programmed translation exceptions. DNA and protein evidence are shown separately.')
        self.protein.toggled.connect(self.invalidate);options_layout.addWidget(self.protein)
        layout.addWidget(self.search_options);self.search_options.hide()
        self.identity.setEnabled(False);self.coverage.setEnabled(False)
        self.similarity.toggled.connect(self.identity.setEnabled);self.similarity.toggled.connect(self.coverage.setEnabled)
        self.similarity.toggled.connect(self.invalidate);self.identity.valueChanged.connect(self.invalidate);self.coverage.valueChanged.connect(self.invalidate)
        self.protein.toggled.connect(self.update_search_summary);self.similarity.toggled.connect(self.update_search_summary)
        self.tabs=QTabWidget();layout.addWidget(self.tabs,1)
        library_page=QWidget();ll=QVBoxLayout(library_page)
        ll.addLayout(library_tools);ll.addLayout(source_tools)
        library_filters=QHBoxLayout();self.template_filter=QLineEdit();self.template_filter.setPlaceholderText('Search library names, types or source accessions…');self.template_filter.setClearButtonEnabled(True)
        self.template_filter.setToolTip('Filter the library list without changing template choices. Find Features searches all checked templates, including checked templates hidden here.')
        self.template_type=QComboBox();self.template_count=QLabel()
        library_filters.addWidget(self.template_filter,1);library_filters.addWidget(self.template_type);library_filters.addWidget(self.template_count);ll.addLayout(library_filters)
        self.template_filter.textChanged.connect(self.filter_templates);self.template_type.currentTextChanged.connect(self.filter_templates)
        scope=QHBoxLayout();scope.addStretch()
        for label,checked in [('Check Visible',True),('Uncheck Visible',False)]:
            button=QPushButton(label);button.clicked.connect(lambda _,value=checked:self.check_templates(value));scope.addWidget(button)
        ll.addLayout(scope)
        self.templates=self._table(["Use","Name","Type","Length (bp)"])
        self.templates.horizontalHeader().setSectionResizeMode(0,QHeaderView.Fixed);self.templates.setColumnWidth(0,40)
        self.templates.horizontalHeader().setSectionResizeMode(3,QHeaderView.Fixed);self.templates.setColumnWidth(3,110)
        self.templates.itemChanged.connect(self.invalidate);ll.addWidget(self.templates)
        self.tabs.addTab(library_page,"Library")
        result_page=QWidget();rl=QVBoxLayout(result_page)
        filters=QHBoxLayout();self.result_filter=_ResultFilter();self.result_filter.setPlaceholderText('Filter names, types, coordinates or notes…');self.result_filter.setClearButtonEnabled(True)
        self.result_count=QLabel('0 of 0 matches');filters.addWidget(self.result_filter,1);filters.addWidget(self.result_count)
        self.full_descriptions=QCheckBox('Full descriptions');self.full_descriptions.setToolTip('Show feature types, DNA scores and the longer source notes. Selected-feature Details remains available in compact view.');filters.addWidget(self.full_descriptions)
        self.previous_match=QPushButton('Previous');self.next_match=QPushButton('Next');filters.addWidget(self.previous_match);filters.addWidget(self.next_match);rl.addLayout(filters)
        self.checked_scope=QLabel('0 checked');self.checked_scope.setTextFormat(Qt.PlainText)
        check_row=QHBoxLayout();check_row.addWidget(self.checked_scope,1)
        self.check_exact_button=QPushButton('Check Exact Matches');self.check_exact_button.setEnabled(False)
        self.check_exact_button.setToolTip('Check visible complete exact DNA/protein matches that are recommended for addition. Existing annotations, unchecked overlapping alternatives, partial matches and hidden rows are unchanged. Alternative definitions can be checked individually after review.')
        self.check_exact_button.clicked.connect(lambda:self.set_visible_checks(True))
        self.uncheck_button=QPushButton('Uncheck Visible');self.uncheck_button.setEnabled(False)
        self.uncheck_button.setToolTip('Uncheck all visible proposals. Checked rows hidden by the filter are unchanged.')
        self.uncheck_button.clicked.connect(lambda:self.set_visible_checks(False))
        check_row.addWidget(self.check_exact_button);check_row.addWidget(self.uncheck_button);rl.addLayout(check_row)
        self.result_filter.textChanged.connect(self.apply_result_filter)
        self.result_filter.step_requested.connect(self.step_match)
        self.result_filter.setToolTip('All words must match names, types, coordinates, notes or existing labels. Enter / Shift+Enter moves to the next / previous visible match. The filter does not change checked choices.')
        self.previous_match.clicked.connect(lambda:self.step_match(-1));self.next_match.clicked.connect(lambda:self.step_match(1))
        QShortcut(QKeySequence.Find,self,activated=self.focus_result_filter)
        self.matches=self._table(["Add","Name","Type","Reference region","Strand","DNA match","Evidence"])
        self.matches.setWordWrap(False)
        self.matches.horizontalHeaderItem(5).setToolTip('DNA identity / DNA template coverage')
        self.matches.cellDoubleClicked.connect(self.jump);self.matches.itemChanged.connect(self._update_apply)
        self.matches.setSelectionMode(QTableWidget.SingleSelection)
        for column,width in ((0,36),(4,46),(5,120),(6,100)):
            self.matches.horizontalHeader().setSectionResizeMode(column,QHeaderView.Fixed);self.matches.setColumnWidth(column,width)
        from ui.cloning_preview import CloningPreview
        self.review_preview=CloningPreview(coordinate_input=False);self.review_preview.views.setTabVisible(2,False)
        self.review_preview._hint='Read-only proposed annotation preview. Nothing is added until you choose Add Features.'
        self.review_preview.notice.setText(self.review_preview._hint)
        preview_page=QWidget();pl=QVBoxLayout(preview_page);pl.setContentsMargins(0,0,0,0)
        self.proposal_label=_ProposalLabel('Select a proposed feature to inspect its location.');self.proposal_label.setTextFormat(Qt.PlainText);self.proposal_label.setWordWrap(True)
        self.details_button=QPushButton('Details…');self.details_button.setEnabled(False)
        self.details_button.setToolTip('Open the selected proposal and its reference DNA in a read-only window. No annotation is added.')
        self.details_button.clicked.connect(self.open_proposal_details)
        detail_row=QHBoxLayout();detail_row.addWidget(self.proposal_label,1);detail_row.addWidget(self.details_button,0,Qt.AlignTop);pl.addLayout(detail_row)
        self.proposal_details=QTextEdit();self.proposal_details.setReadOnly(True);self.proposal_details.setMinimumHeight(80);self.proposal_details.setPlaceholderText('Annotation notes and source information')
        self.full_descriptions.toggled.connect(self.set_full_descriptions)
        self.detail_split=QSplitter(Qt.Vertical);self.detail_split.setChildrenCollapsible(False)
        self.detail_split.addWidget(self.review_preview);self.detail_split.addWidget(self.proposal_details)
        self.detail_split.setStretchFactor(0,3);self.detail_split.setStretchFactor(1,1);self.detail_split.setSizes([360,140]);pl.addWidget(self.detail_split,1)
        self.review_split=QSplitter(Qt.Horizontal);self.review_split.addWidget(self.matches);self.review_split.addWidget(preview_page);self.review_split.setChildrenCollapsible(False);self.review_split.setSizes([610,550]);rl.addWidget(self.review_split)
        self.matches.currentCellChanged.connect(lambda row,*_:self.show_match(row))
        self.tabs.addTab(result_page,"Detected Features")
        self.set_full_descriptions(False)
        self.status=QLabel("Built-in features are ready. Find Features searches the current DNA; adding annotations is a separate step.")
        self.status.setWordWrap(True);layout.addWidget(self.status)
        self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();layout.addWidget(self.progress)
        row=QHBoxLayout()
        self.detect_button=QPushButton("Find Features");self.detect_button.clicked.connect(self.detect);row.addWidget(self.detect_button)
        self.cancel_button=QPushButton("Cancel Search");self.cancel_button.clicked.connect(self.cancel);self.cancel_button.setEnabled(False);row.addWidget(self.cancel_button)
        self.apply_button=QPushButton("Add Selected Features");self.apply_button.setProperty("primary","true")
        self.apply_button.setEnabled(False);self.apply_button.clicked.connect(self.apply);row.addWidget(self.apply_button)
        row.addStretch();close=QPushButton("Close");close.clicked.connect(self.accept);row.addWidget(close);layout.addLayout(row)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed)
        self.job.failed.connect(self.status.setText);self.job.busy_changed.connect(self.busy)
        core.subscribe("sequence_loaded",self.invalidate);core.subscribe("sequence_edited",self.invalidate)
        self.finished.connect(self.cleanup)
        self.refresh()
        self.update_search_summary()
        if auto_detect:QTimer.singleShot(0,self._auto_search)

    def _auto_search(self):
        if not self._closed and self.isVisible():self.detect()

    def set_options_expanded(self,expanded):
        self.search_options.setVisible(expanded);self.options_button.setArrowType(Qt.DownArrow if expanded else Qt.RightArrow)

    def update_search_summary(self,*_):
        kinds=['DNA']+(['protein'] if self.protein.isChecked() else [])+(['similarity'] if self.similarity.isChecked() else [])
        self.options_button.setText('Search Options · '+' + '.join(kinds))

    def set_full_descriptions(self,enabled):
        self.proposal_details.setVisible(enabled)
        for column in (2,5):self.matches.setColumnHidden(column,not enabled)

    @staticmethod
    def _table(headers):
        table=QTableWidget(0,len(headers));table.setHorizontalHeaderLabels(headers)
        table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        table.setEditTriggers(QTableWidget.NoEditTriggers);table.setSelectionBehavior(QTableWidget.SelectRows)
        return table

    def refresh(self):
        self.templates.blockSignals(True);self.templates.setRowCount(len(self.library.templates))
        for row,template in enumerate(self.library.templates):
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);check.setCheckState(Qt.Checked)
            self.templates.setItem(row,0,check)
            for column,value in enumerate([template["name"],template["type"],len(template["sequence"])],1):
                item=QTableWidgetItem(str(value));item.setToolTip(template['notes']+'\n'+str(template['qualifiers'].get('citation','')));self.templates.setItem(row,column,item)
        self.templates.blockSignals(False)
        kind=self.template_type.currentText();self.template_type.blockSignals(True);self.template_type.clear();self.template_type.addItem('All feature types')
        self.template_type.addItems(sorted({t['type'] for t in self.library.templates}));self.template_type.setCurrentIndex(max(0,self.template_type.findText(kind)));self.template_type.blockSignals(False)
        if not self.path:self.path_label.setText(f'{len(self.library.templates):,} templates loaded')
        if self.local_report:
            report=self.local_report;duplicates=report['source_features']-report['loaded_templates']
            self.library_source_label.setText(f"{len(self.library.templates):,} templates · User-selected reference")
            self.library_source_label.setToolTip(f"Selected reference: {report['source_features']:,} entries; {duplicates:,} duplicate definitions consolidated; {len(report['skipped']):,} unsupported entries. Source DNA is read-only.")
        elif self.local_error:self.library_source_label.setText('Reference could not be loaded: '+self.local_error+'. Independent built-ins remain available.')
        else:self.library_source_label.setText('Independent built-in library' if not self.path else 'Opened feature library: '+self.path)
        self.filter_templates()

    def filter_templates(self,*_):
        terms=self.template_filter.text().casefold().split();kind=self.template_type.currentText();visible=0
        for row,template in enumerate(self.library.templates):
            text=' '.join([template['name'],template['type'],str(template['qualifiers'].get('source_accession',''))]).casefold()
            show=(kind=='All feature types' or kind==template['type']) and all(term in text for term in terms)
            self.templates.setRowHidden(row,not show);visible+=int(show)
        self.template_count.setText(f'{visible:,} of {len(self.library.templates):,}')

    def check_templates(self,checked):
        self.templates.blockSignals(True)
        for row in range(len(self.library.templates)):
            if not self.templates.isRowHidden(row):self.templates.item(row,0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.templates.blockSignals(False);self.invalidate()

    def busy(self,active):
        self.progress.setVisible(active);self.cancel_button.setEnabled(active);self.detect_button.setEnabled(not active)

    def review_existing_coding_orders(self):
        from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
        self.invalidate()
        try:dialog=DetectedFeatureRepairDialog(self.core,self.library,self,target_current=lambda:not self._closed)
        except ValueError as error:self.status.setText(str(error));return
        try:
            dialog.exec()
            if dialog.applied_count and not self._closed:self.detect()
        finally:dialog.deleteLater()

    def invalidate(self,*_):
        if hasattr(self,"job"):self.job.cancel()
        self._detection_source=None
        self.results=[];self._existing_annotations={};self._alternative_rows=set();self._alternative_notes={};self.matches.blockSignals(True);self.matches.setRowCount(0);self.matches.blockSignals(False);self.apply_button.setEnabled(False)
        self.clear_proposal_preview();self.apply_result_filter()
        self.status.setText("Inputs changed. Find features again to review current matches.")

    def cancel(self):
        self.invalidate();self.status.setText("Feature search cancelled.")

    def cleanup(self,*_):
        self._closed=True;self._detection_source=None
        self.job.cancel();self.core.unsubscribe("sequence_loaded",self.invalidate);self.core.unsubscribe("sequence_edited",self.invalidate)

    def import_features(self):
        if self.core.sequence is None:self.status.setText("Open an annotated DNA document first.");return
        added=0;skipped=[]
        for feature in self.core.sequence.features:
            try:added+=int(self.library.add(template_from_feature(self.core.sequence,feature)))
            except ValueError as exc:skipped.append(f"{feature.name}: {exc}")
        self.invalidate();self.refresh()
        message=f"Added {added} templates; {len(self.library.templates)} in the library."
        if skipped:message+=f" Skipped {len(skipped)} unsupported features. Hover here for details."
        self.status.setText(message);self.status.setToolTip("\n".join(skipped))

    def add_starter(self):
        from core.common_features import starter_library
        count=sum(int(self.library.add(t)) for t in starter_library().templates)
        self.invalidate();self.refresh();self.status.setText(f"Added {count} reviewed published motifs. Template notes retain their source; functional identity still requires review.")

    def add_published(self):
        from core.common_features import published_library
        try:
            count=sum(int(self.library.add(t)) for t in published_library().templates)
            self.invalidate();self.refresh();self.status.setText(f'Added {count} public vector feature templates. Source accession, version and coordinates are retained in each template. Review matches before adding annotations.')
        except (OSError,ValueError) as exc:QMessageBox.warning(self,'Cannot load public library',str(exc))

    def load(self):
        path,_=QFileDialog.getOpenFileName(self,"Open feature library","","Feature libraries (*.ggefeatures *.json *.ftrs *.dna)")
        if not path:return
        try:
            if path.lower().endswith(('.ftrs','.dna')):
                from core.feature_sources import read_feature_reference
                library,report=read_feature_reference(path)
            else:library=FeatureLibrary.load(path);report=None
            self.invalidate();self.library=library;self.local_report=report;self.local_error='';self.path=path;self.path_label.setText(path);self.refresh()
            self.status.setText(f"Loaded {len(library.templates)} templates. Select which templates to detect.")
            if report and report['skipped']:self.status.setText(self.status.text()+f" {len(report['skipped'])} unsupported entries were skipped; hover for details.");self.status.setToolTip('\n'.join(e['name']+': '+e['reason'] for e in report['skipped']))
        except (OSError,ValueError) as exc:QMessageBox.warning(self,"Cannot open library",str(exc))

    def save(self):
        path,_=QFileDialog.getSaveFileName(self,"Save feature library",self.path or "Custom_features.ggefeatures","Govinde feature library (*.ggefeatures)")
        if not path:return
        try:
            self.library.save(path);self.path=path;self.path_label.setText(path);self.status.setText(f"Saved {len(self.library.templates)} templates.")
        except (OSError,ValueError) as exc:QMessageBox.warning(self,"Cannot save library",str(exc))

    def detect(self):
        self.invalidate()
        if self.core.sequence is None:self.status.setText("Open a target DNA document first.");return
        chosen=[template for row,template in enumerate(self.library.templates) if self.templates.item(row,0).checkState()==Qt.Checked]
        if not chosen:self.status.setText("Select at least one library template.");return
        self._detection_source=content_fingerprint(self.core.sequence)
        self.status.setText("Finding feature matches…")
        self.job.start("features",sequence=self.core.sequence.to_dict(),templates=chosen,similarity=self.similarity.isChecked(),min_identity=self.identity.value()/100,min_coverage=self.coverage.value()/100,protein=self.protein.isChecked())

    def _source_matches(self):
        return self._detection_source is not None and self.core.sequence is not None and content_fingerprint(self.core.sequence)==self._detection_source

    def completed(self,result):
        if not self._source_matches():
            self.invalidate();self.status.setText('Source changed. Find features again before adding annotations.');return
        self.results=[Feature.from_dict(data) for data in result["features"]]
        regions={}
        for existing in self.core.sequence.features:regions.setdefault(feature_key(existing)[1:],[]).append(existing.name or existing.type)
        self._existing_annotations={row:regions[feature_key(f)[1:]] for row,f in enumerate(self.results) if feature_key(f)[1:] in regions}
        from core.feature_proposals import recommend_proposals
        self._alternative_rows,self._alternative_notes=recommend_proposals(self.results,regions)
        self.matches.blockSignals(True);self.matches.setRowCount(len(self.results))
        for row,feature in enumerate(self.results):
            check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable)
            identity=float(feature.qualifiers.get("gge_match_identity",1));coverage=float(feature.qualifiers.get("gge_match_coverage",1))
            exact_protein=feature.qualifiers.get('gge_match_method')=='exact_protein'
            motif_review=feature.qualifiers.get('gge_match_short_motif')=='true' or feature.qualifiers.get('gge_match_method')=='iupac_dna'
            check.setCheckState(Qt.Checked if (identity==coverage==1 or exact_protein) and not motif_review and row not in self._existing_annotations and row not in self._alternative_rows else Qt.Unchecked)
            self.matches.setItem(row,0,check)
            region=", ".join(f"{a+1}–{b}" for a,b in feature.parts or [(feature.start,feature.end)])
            for column,value in enumerate([feature.name,feature.type,region,"+" if feature.strand==1 else "−",f"{identity:.1%} / {coverage:.1%}"],1):
                item=QTableWidgetItem(value);item.setToolTip(value);self.matches.setItem(row,column,item)
            evidence={'exact_dna':'Exact DNA','exact_protein':'Protein 100%','local_dna_alignment':'Similar DNA','iupac_dna':'IUPAC match'}.get(feature.qualifiers.get('gge_match_method'),'DNA match')
            if feature.qualifiers.get('gge_match_short_motif')=='true':evidence='Short motif'
            self.matches.setItem(row,6,QTableWidgetItem(evidence))
            if row in self._alternative_rows:self.matches.item(row,6).setText('Review overlap');self.matches.item(row,6).setToolTip(self._alternative_notes[row])
            if exact_protein:
                self.matches.item(row,6).setToolTip('100% protein identity and complete protein coverage. DNA identity / DNA template coverage are reported separately in the DNA match column.')
        self.matches.resizeRowsToContents()
        self.matches.blockSignals(False)
        self._update_apply();self.tabs.setCurrentIndex(1)
        self.apply_result_filter()
        self.status.setText(f"Found {len(self.results)} proposed matches. Similar/partial matches start unchecked. "+
            (f"{sum(f.qualifiers.get('gge_match_short_motif')=='true' or f.qualifiers.get('gge_match_method')=='iupac_dna' for f in self.results)} short/ambiguous motifs require individual review. " if any(f.qualifiers.get('gge_match_short_motif')=='true' or f.qualifiers.get('gge_match_method')=='iupac_dna' for f in self.results) else '')+
            (f"{len(self._existing_annotations)} cover an existing annotation with the same type/strand and start unchecked. " if self._existing_annotations else '')+
            (f'{len(self._alternative_rows)} overlapping alternative definitions start unchecked. ' if self._alternative_rows else '')+
            'Select a row to inspect its proposed annotation before adding.'+(' Large DNA comparisons use seeded candidate windows; diverged or short fragments may be missed.' if self.similarity.isChecked() else ''))

    def focus_result_filter(self):
        self.tabs.setCurrentIndex(1);self.result_filter.setFocus();self.result_filter.selectAll()

    def visible_matches(self):
        return [row for row in range(len(self.results)) if not self.matches.isRowHidden(row)]

    def apply_result_filter(self,*_):
        terms=self.result_filter.text().casefold().split();selected=self.matches.currentRow()
        self.matches.blockSignals(True)
        try:
            for row,feature in enumerate(self.results):
                text=' '.join(self.matches.item(row,col).text() for col in range(1,7))+' '+feature.qualifiers.get('gge_match_template_notes',feature.notes)+' '+' '.join(self._existing_annotations.get(row,[]))+' '+self._alternative_notes.get(row,'')+(' reverse -' if feature.strand<0 else ' forward +')
                self.matches.setRowHidden(row,not all(term in text.casefold() for term in terms))
            visible=self.visible_matches()
            target=selected if selected in visible else visible[0] if visible else -1
            if target>=0:self.matches.setCurrentCell(target,1);self.matches.selectRow(target)
            else:self.matches.clearSelection();self.matches.setCurrentCell(-1,-1)
        finally:self.matches.blockSignals(False)
        self.result_count.setText(f'{len(visible):,} of {len(self.results):,} matches')
        self.previous_match.setEnabled(bool(visible));self.next_match.setEnabled(bool(visible))
        if target>=0:self.show_match(target)
        else:
            self.clear_proposal_preview()
            if self.results:self.proposal_label.setText('No proposals match the filter. Clear the filter to review all results.')
        self._update_apply()

    def step_match(self,direction):
        visible=self.visible_matches()
        if not visible:return
        row=self.matches.currentRow();index=visible.index(row) if row in visible else (-1 if direction>0 else 0)
        target=visible[(index+direction)%len(visible)]
        self.matches.setCurrentCell(target,1);self.matches.selectRow(target);self.matches.scrollToItem(self.matches.item(target,1))

    def clear_proposal_preview(self):
        self._previewed_feature=None
        self.details_button.setEnabled(False)
        self.review_preview.map.set_sequence(None);self.review_preview.sync_source()
        self.proposal_label.setText('Select a proposed feature to inspect its location.')
        self.proposal_details.clear();self.proposal_label.setToolTip('');self.review_preview.notice.setText(self.review_preview._hint)

    def show_match(self,row):
        if not 0<=row<len(self.results) or self.matches.isRowHidden(row):self.clear_proposal_preview();return
        if not self._source_matches():
            self.invalidate();self.status.setText('Source changed. Find features again before reviewing annotations.');return
        from core.sequence import Sequence
        from core.primers import Primer
        from copy import deepcopy
        source=self.core.sequence;feature=self.results[row]
        if self._previewed_feature is feature and self.review_preview.map.sequence is not None:return
        proposed=feature.copy()
        model=Sequence(name=source.name,seq=source.seq,topology=source.topology,
            features=[f.copy() for f in source.features]+[proposed],
            primers=[Primer.from_dict(p.to_dict()) for p in source.primers],
            dna_colors=deepcopy(source.dna_colors),history_colors=deepcopy(source.history_colors),hybridization=deepcopy(source.hybridization))
        self.review_preview.map.set_sequence(model);self.review_preview.sync_source()
        self.review_preview.map.select_feature(proposed);self.review_preview._map_feature(proposed)
        self._previewed_feature=feature
        self.details_button.setEnabled(True)
        identity=float(feature.qualifiers.get('gge_match_identity',1));coverage=float(feature.qualifiers.get('gge_match_coverage',1))
        kind='Exact protein' if feature.qualifiers.get('gge_match_method')=='exact_protein' else 'Exact' if identity==coverage==1 else 'Putative partial/similar'
        inclusion='checked for addition' if self.matches.item(row,0).checkState()==Qt.Checked else 'not checked for addition'
        full_name=feature.name or feature.type;name=full_name[:120]+('…' if len(full_name)>120 else '')
        self.proposal_label.setText(f'{kind} proposal — {name} · {identity:.1%} DNA identity / {coverage:.1%} coverage · {inclusion}. Not yet added.')
        from html import escape
        self.proposal_label.setToolTip('<qt>'+escape(full_name)+'</qt>')
        details=['Feature: '+full_name]
        if row in self._existing_annotations:details.append('Existing annotation at the same region, type and strand: '+', '.join(self._existing_annotations[row])+'. This proposal starts unchecked; review whether another label is needed.')
        if row in self._alternative_notes:details.append(self._alternative_notes[row])
        details.append(feature.notes)
        fields=(('gge_match_method','Match method'),('gge_match_template_name','Library template'),
            ('gge_match_template_type','Template type'),('gge_match_template_length','Template length (bp)'),
            ('inference','Match inference'),('citation','Citation'),('source_accession','Source accession'),
            ('gge_library_file','Local reference file'),('gge_library_sha256','Local reference checksum'),
            ('source_region_1based','Template source region (1-based)'),('gge_template_inference','Template inference'),
            ('gge_translation_review','Translation review'))
        for key,label in fields:
            value=feature.qualifiers.get(key)
            if key=='gge_match_method':value={'exact_dna':'Exact DNA search','exact_protein':'Exact translated protein search','local_dna_alignment':'Local DNA alignment','iupac_dna':'Full IUPAC-compatible DNA search'}.get(value,value)
            if value:details.append(label+': '+str(value))
        self.proposal_details.setPlainText('\n'.join(text for text in details if text))

    def open_proposal_details(self):
        row=self.matches.currentRow()
        if not self._source_matches():
            self.invalidate();self.status.setText('Source changed. Find features again before reviewing annotations.');return
        if not 0<=row<len(self.results) or self.matches.isRowHidden(row):return
        self.show_match(row)
        model=self.review_preview.map.sequence
        if model is None or self._previewed_feature is not self.results[row]:return
        from ui.annotation_inspector import AnnotationInspector
        inspector=AnnotationInspector.for_feature(model,model.features[-1],parent=self)
        inspector.details.setPlainText(self.proposal_label.text()+'\n\n'+self.proposal_details.toPlainText()+'\n\n'+inspector.details.toPlainText())
        try:inspector.exec()
        finally:inspector.deleteLater()

    def _update_apply(self,*_):
        count=sum(self.matches.item(row,0).checkState()==Qt.Checked for row in range(len(self.results)))
        hidden=sum(self.matches.isRowHidden(row) and self.matches.item(row,0).checkState()==Qt.Checked for row in range(len(self.results)))
        self.checked_scope.setText(f'{count:,} checked in total'+(f" · {hidden:,} checked {'match' if hidden==1 else 'matches'} hidden by the filter" if hidden else ''))
        self.apply_button.setToolTip('Add all checked proposals, including checked rows hidden by the list filter.')
        self.apply_button.setEnabled(count>0);self.apply_button.setText(f'Add {count} Features' if count!=1 else 'Add 1 Feature')
        visible=self.visible_matches()
        self.check_exact_button.setEnabled(any(self._eligible_exact(row) and self.matches.item(row,0).checkState()!=Qt.Checked for row in visible))
        self.uncheck_button.setEnabled(any(self.matches.item(row,0).checkState()==Qt.Checked for row in visible))
        row=self.matches.currentRow()
        if 0<=row<len(self.results) and self.proposal_label.text().endswith('Not yet added.'):
            old=self.proposal_label.text();prefix=old.rsplit(' · ',1)[0]
            self.proposal_label.setText(prefix+(' · checked for addition. Not yet added.' if self.matches.item(row,0).checkState()==Qt.Checked else ' · not checked for addition. Not yet added.'))

    def _eligible_exact(self,row):
        feature=self.results[row]
        return (row not in self._existing_annotations and row not in self._alternative_rows and
            feature.qualifiers.get('gge_match_short_motif')!='true' and feature.qualifiers.get('gge_match_method')!='iupac_dna' and
            (feature.qualifiers.get('gge_match_method')=='exact_protein' or
             float(feature.qualifiers.get('gge_match_identity',1))==1 and
             float(feature.qualifiers.get('gge_match_coverage',1))==1))

    def set_visible_checks(self,checked):
        if not self._source_matches():
            self.invalidate();self.status.setText('Source changed. Find features again before changing proposal choices.');return
        self.matches.blockSignals(True)
        try:
            for row in self.visible_matches():
                if not checked or self._eligible_exact(row):
                    self.matches.item(row,0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        finally:self.matches.blockSignals(False)
        self._update_apply()

    def apply(self):
        if not self._source_matches():
            self.invalidate();self.status.setText('Source changed. Find features again before adding annotations.');return
        selected=[feature for row,feature in enumerate(self.results) if self.matches.item(row,0).checkState()==Qt.Checked]
        count=self.core.add_features(selected)
        self.status.setText(f"Added {count} features. Undo removes this batch in one step.")

    def jump(self,row,column):
        if self._source_matches() and 0<=row<len(self.results) and not self.matches.isRowHidden(row):
            feature=self.results[row];self.position_requested.emit(feature.parts[0][0] if feature.parts else feature.start)
