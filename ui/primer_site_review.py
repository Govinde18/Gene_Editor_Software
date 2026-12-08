"""Asynchronous primer-site review before a central-library primer annotation."""
from copy import deepcopy
from PySide6.QtCore import Qt,Signal
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QProgressBar,QPlainTextEdit,QComboBox,QSpinBox,QDoubleSpinBox,QCheckBox,QSplitter
from core.compatibility import content_fingerprint
from core.primers import Primer
from ui.analysis_job import AnalysisJob


def binding_region(primer,length):
    if primer.end<=length:return f'{primer.start+1}–{primer.end}'
    return f'{primer.start+1}–{length}; 1–{primer.end-length} (across origin)'


class PrimerSiteReview(QDialog):
    position_requested=Signal(object)
    applied=Signal(int)
    def __init__(self,core,entries,parent=None,target_current=None):
        super().__init__(parent);self.core=core;self.entries=deepcopy(entries);self.target_current=target_current or (lambda:True);self.result=None;self.fingerprint=None
        self.setWindowTitle('Review Library Primer Sites');self.resize(1250,800);layout=QVBoxLayout(self)
        self.target=QLabel();self.target.setTextFormat(Qt.PlainText);layout.addWidget(self.target)
        note=QLabel('Search both strands, including circular-origin sites. The 3′-anchored mode finds the longest supported annealed suffix; an unmatched 5′ prefix is not assumed to be a designed cloning tail. Tailed/mismatched candidates start unchecked. Tm estimates do not establish experimental success.');note.setWordWrap(True);layout.addWidget(note)
        controls=QHBoxLayout();self.mode=QComboBox();self.mode.addItem('Full-length exact sites','exact');self.mode.addItem('3′-anchored sites / 5′ prefixes','hybridization');controls.addWidget(self.mode)
        controls.addWidget(QLabel('Minimum annealed nt'));self.min_match=QSpinBox();self.min_match.setRange(8,100);self.min_match.setValue(12);controls.addWidget(self.min_match)
        self.mismatch=QCheckBox('Allow one internal mismatch');controls.addWidget(self.mismatch);self.filter_tm=QCheckBox('Minimum Tm (°C)');controls.addWidget(self.filter_tm);self.min_tm=QDoubleSpinBox();self.min_tm.setRange(-50,100);self.min_tm.setValue(40);controls.addWidget(self.min_tm);controls.addStretch();layout.addLayout(controls)
        self.table=QTableWidget(0,9);self.table.setHorizontalHeaderLabels(['Add','Primer','Ordered oligo 5′→3′','Binding region (1-based)','Strand','Annealed nt','5′ prefix nt','Mismatches','Annealed Tm (°C)']);self.table.setEditTriggers(QTableWidget.NoEditTriggers);self.table.setSelectionBehavior(QTableWidget.SelectRows);self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.table.horizontalHeader().setSectionResizeMode(2,QHeaderView.Stretch)
        self.details=QPlainTextEdit();self.details.setReadOnly(True)
        from ui import theme
        self.details.setFont(theme.mono_font(10));self.details.setStyleSheet(f'QPlainTextEdit {{font-family: "{theme.mono_font(10).family()}"; font-size: 10pt;}}');self.details.setLineWrapMode(QPlainTextEdit.NoWrap)
        split=QSplitter(Qt.Vertical);split.addWidget(self.table);split.addWidget(self.details);split.setSizes([300,170]);layout.addWidget(split,1)
        self.notes=QPlainTextEdit();self.notes.setReadOnly(True);self.notes.setMaximumHeight(80);layout.addWidget(self.notes)
        self.status=QLabel();self.status.setWordWrap(True);self.status.setTextFormat(Qt.PlainText);layout.addWidget(self.status);self.progress=QProgressBar();self.progress.setRange(0,0);self.progress.hide();layout.addWidget(self.progress)
        row=QHBoxLayout();self.find=QPushButton('Find Sites Again');self.find.clicked.connect(self.run);row.addWidget(self.find)
        for label,checked in [('Check All',True),('Clear Checks',False)]:
            button=QPushButton(label);button.clicked.connect(lambda _,checked=checked:self.check_all(checked));row.addWidget(button)
        cancel=QPushButton('Cancel Search');cancel.clicked.connect(lambda:self.invalidate('Search cancelled.'));row.addWidget(cancel);row.addStretch();layout.addLayout(row);row=QHBoxLayout();self.go=QPushButton('Show Selected Site in Sequence');self.go.clicked.connect(self.show_site);row.addWidget(self.go);self.add=QPushButton('Add Checked Sites');self.add.clicked.connect(self.apply);row.addWidget(self.add);close=QPushButton('Close');close.clicked.connect(self.reject);row.addStretch();row.addWidget(close);layout.addLayout(row)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self.completed);self.job.failed.connect(self.fail);self.job.busy_changed.connect(self.busy);self.finished.connect(lambda *_:self.job.cancel());self.table.itemChanged.connect(self.update_buttons);self.table.cellDoubleClicked.connect(lambda *_:self.show_site());self.table.itemSelectionChanged.connect(self.describe_site)
        self.mode.currentIndexChanged.connect(self.parameters_changed);self.min_match.valueChanged.connect(self.parameters_changed);self.mismatch.toggled.connect(self.parameters_changed);self.filter_tm.toggled.connect(self.parameters_changed);self.min_tm.valueChanged.connect(self.parameters_changed);self.parameters_changed()
    def options(self):
        hybrid=self.mode.currentData()=='hybridization'
        return dict(mode=self.mode.currentData(),min_match=self.min_match.value() if hybrid else 12,min_tm=self.min_tm.value() if self.filter_tm.isChecked() else None,allow_mismatch=self.mismatch.isChecked() if hybrid else False)
    def parameters_changed(self,*_):
        hybrid=self.mode.currentData()=='hybridization';self.min_match.setEnabled(hybrid);self.mismatch.setEnabled(hybrid);self.min_tm.setEnabled(self.filter_tm.isChecked());self.invalidate('Search settings changed. Find sites to preview current criteria.')
    def current(self):
        return self.target_available() and self.fingerprint==content_fingerprint(self.core.sequence) and (self.result is None or self.result.get('options',self.options())==self.options())
    def target_available(self):
        try:return self.target_current() and self.core.sequence is not None
        except (RuntimeError,ReferenceError):return False
    def invalidate(self,message):
        self.job.cancel();self.result=None;self.table.setRowCount(0);self.add.setEnabled(False);self.go.setEnabled(False);self.notes.clear();self.details.clear();self.status.setText(message)
    def run(self):
        self.invalidate('Finding library primer sites in a local background process…')
        if not self.target_available():self.status.setText('Return to the original open DNA document before finding sites again.');return
        self.fingerprint=content_fingerprint(self.core.sequence);self.target.setText('Target: '+self.core.display_name)
        sequence={k:v for k,v in self.core.sequence.to_dict().items() if k in ('name','seq','topology','primers')}
        self.job.start('primer_library',sequence=sequence,entries=self.entries,options=self.options())
    def busy(self,active):self.progress.setVisible(active);self.find.setEnabled(not active)
    def fail(self,message):self.invalidate(message)
    def completed(self,result):
        if not self.current() or result.get('options',self.options())!=self.options():self.invalidate('The target document or search settings changed. Find sites again.');return
        self.result=result;self.table.blockSignals(True);self.table.setRowCount(len(result['sites']))
        for row,site in enumerate(result['sites']):
            primer=Primer.from_dict(site['primer']);check=QTableWidgetItem();check.setFlags(Qt.ItemIsEnabled|Qt.ItemIsUserCheckable);check.setCheckState(Qt.Checked if site.get('checked',True) else Qt.Unchecked);self.table.setItem(row,0,check)
            for col,value in enumerate((primer.name,primer.sequence,binding_region(primer,result['length']),'Forward (+)' if primer.strand==1 else 'Reverse (−)',str(site.get('annealed_length',primer.end-primer.start)),str(len(site.get('prefix',''))),str(len(site.get('mismatch_positions',[]))),f"{site['tm']:.1f}" if site['tm'] is not None else 'Unavailable'),1):
                item=QTableWidgetItem(value);item.setToolTip(value);self.table.setItem(row,col,item)
        self.table.blockSignals(False)
        if result['sites']:self.table.selectRow(0)
        self.notes.setPlainText('\n'.join(item['name']+': '+item['reason'] for item in result['omitted']) or 'All selected primers had a site meeting these criteria (existing sites may have been skipped).')
        self.status.setText(f"{len(result['sites'])} new sites; {result['duplicates']} existing/repeated sites skipped. {len(result['omitted'])} primers without qualifying sites. No document changes have been applied.");self.update_buttons()
    def describe_site(self):
        if self.result is None:return
        row=self.table.currentRow()
        if not 0<=row<len(self.result['sites']):return
        site=self.result['sites'][row];primer=Primer.from_dict(site['primer']);annealed=site.get('annealed',primer.sequence);observed=site.get('observed',annealed);prefix=site.get('prefix','');markers=''.join('|' if a==b else '^' for a,b in zip(annealed,observed));tm=site['tm']
        lines=[primer.name+' — '+binding_region(primer,self.result['length']),
            'Ordered oligo 5′→3′: '+primer.sequence,
            'Unmatched 5′ prefix: '+(prefix or '(none)'),
            'Annealed oligo 5′→3′: '+annealed,
            '                     '+markers,
            'Oriented reference:  '+observed,
            'Mismatch positions in ordered oligo (1-based): '+(', '.join(map(str,site.get('mismatch_positions',[]))) or 'none'),
            'Annealed-segment Tm: '+(f'{tm:.1f} °C' if tm is not None else 'unavailable; no value invented'),
            'Tm defaults: 50 mM Na+, 1.5 mM Mg2+, 0.2 mM total dNTP, 500 nM total oligo. Standard nearest-neighbor settings.',
            'Reference letters are oriented 5′→3′ with the primer; this is sequence-match evidence, not experimental binding validation.']
        if site.get('mismatch_positions'):lines.append('Mismatch review is limited to one internal substitution with matched terminal bases. Unsupported thermodynamic estimates remain unavailable.')
        self.details.setPlainText('\n'.join(lines))
    def check_all(self,checked):
        self.table.blockSignals(True)
        for row in range(self.table.rowCount()):self.table.item(row,0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.table.blockSignals(False);self.update_buttons()
    def update_buttons(self,*_):
        count=sum(self.table.item(row,0).checkState()==Qt.Checked for row in range(self.table.rowCount()));self.add.setText(f'Add Checked Sites ({count})');self.add.setEnabled(self.result is not None and count>0);self.go.setEnabled(self.result is not None and bool(self.result['sites']))
    def show_site(self):
        if not self.result:return
        if not self.current():self.invalidate('The target document changed. Find sites again before navigating or applying.');return
        row=self.table.currentRow()
        if 0<=row<len(self.result['sites']):self.position_requested.emit(Primer.from_dict(self.result['sites'][row]['primer']))
    def apply(self):
        if not self.result:return
        if not self.current():self.invalidate('The target document changed or closed. Find sites again before applying.');return
        selected=[Primer.from_dict(site['primer']) for row,site in enumerate(self.result['sites']) if self.table.item(row,0).checkState()==Qt.Checked]
        if not selected:return
        from core.commands import DocumentCommand
        reviewed=[dict(deepcopy(site),checked=True) for row,site in enumerate(self.result['sites']) if self.table.item(row,0).checkState()==Qt.Checked]
        provenance=dict(version=1,reference_sha256=self.result['reference_sha256'],length=self.result['length'],circular=self.result['circular'],options=deepcopy(self.options()),sites=reviewed)
        from core.compatibility import validate_metadata
        try:metadata=validate_metadata(dict(self.core.sequence.file_metadata,primer_library_review=provenance))
        except ValueError as error:self.status.setText('Cannot add these sites without exceeding native metadata limits: '+str(error));return
        def annotate(sequence):
            sequence.primers.extend([Primer.from_dict(p.to_dict()) for p in selected])
            sequence.file_metadata=deepcopy(metadata)
        self.core.do(DocumentCommand('primer','Add reviewed library primer sites',annotate))
        self.applied.emit(len(selected));self.accept()
