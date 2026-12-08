"""Inline vector PCR and restriction preparation beside the annotated source."""
from PySide6.QtCore import Qt,QTimer
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QFormLayout,QLabel,
    QLineEdit,QCheckBox,QPushButton,QRadioButton,QButtonGroup,QToolButton,
    QComboBox,QSplitter,QSizePolicy,QListWidget,QListWidgetItem,QAbstractItemView,
    QTableWidget,QTableWidgetItem,QHeaderView)
from core.cloning_pcr import prepare_cloning_pcr
from core.primers import reverse_complement
from core.compatibility import content_fingerprint
from core.workspace_state import reference_hash
from ui.gibson_fragment_controls import PrimerChoice
import ui.theme as theme


class GibsonVectorControls(QWidget):
    def __init__(self,workspace,old_form):
        super().__init__();self.workspace=workspace;self.owner=workspace.owner;self.loading=False
        self.manual={};self._source_key=None;self._signature=None;self._states={};self._generated=False
        self.timer=QTimer(self);self.timer.setSingleShot(True);self.timer.timeout.connect(self.review)
        layout=QVBoxLayout(self);layout.setContentsMargins(10,8,10,8);layout.setSpacing(8)
        self.setStyleSheet('QLineEdit {padding: 3px;} QPushButton {padding: 3px 9px;} QComboBox {padding: 3px 7px;}')
        self.choices=[];self.sequences=[];self.phosphates=[]
        for i in range(2):
            row=QHBoxLayout();row.addWidget(QLabel('Primer '+str(i+1)+':'));choice=PrimerChoice();choice.setEditable(True)
            choice.lineEdit().setPlaceholderText('<Vector.FOR>' if i==0 else '<Vector.REV>');choice.setMinimumWidth(140)
            choice.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed);row.addWidget(choice,1);row.addStretch(1);layout.addLayout(row)
            row=QHBoxLayout();row.addWidget(QLabel('5′'));sequence=QLineEdit();sequence.setFont(theme.mono_font(10));sequence.setMaxLength(300)
            sequence.setPlaceholderText('Enter primer sequence or choose a saved primer');sequence.setAccessibleName('Vector primer '+str(i+1)+' sequence (5′ to 3′)')
            row.addWidget(sequence,1);row.addWidget(QLabel('3′'));layout.addLayout(row)
            row=QHBoxLayout();phosphate=QCheckBox('5′ Phosphorylated');row.addWidget(phosphate);row.addStretch()
            reverse=QPushButton('Reverse Complement');reverse.clicked.connect(lambda checked=False,index=i:self.reverse(index));row.addWidget(reverse);layout.addLayout(row)
            self.choices.append(choice);self.sequences.append(sequence);self.phosphates.append(phosphate)
            choice.activated.connect(lambda index,which=i:self.choose_primer(which,index));choice.lineEdit().textEdited.connect(self.edited)
            sequence.textEdited.connect(self.edited);phosphate.toggled.connect(self.edited)
        preview=workspace.workflow.previews[0];preview.parentWidget().layout().addWidget(self)
        self.enzyme_page=QWidget();enzyme_layout=QVBoxLayout(self.enzyme_page);enzyme_layout.addWidget(QLabel('Common restriction enzymes · double-click a site to select it'))
        self.enzyme_table=QTableWidget(0,3);self.enzyme_table.setHorizontalHeaderLabels(['Enzyme','Site','Cut before base']);self.enzyme_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.enzyme_table.setEditTriggers(QTableWidget.NoEditTriggers);self.enzyme_table.setSelectionBehavior(QTableWidget.SelectRows);enzyme_layout.addWidget(self.enzyme_table)
        self._enzyme_sites=[];self._enzyme_key=None;preview.views.insertTab(2,self.enzyme_page,'Enzymes');self.enzyme_table.cellDoubleClicked.connect(self.select_enzyme)
        parent=old_form.parentWidget();old_form.hide()
        self.sidebar=QWidget();self.sidebar.setFont(theme.ui_font(9));self.sidebar.setStyleSheet('QComboBox, QLineEdit, QSpinBox {padding: 2px 5px;} QPushButton {padding: 3px 7px;}')
        right=QVBoxLayout(self.sidebar);right.setContentsMargins(2,2,2,2);right.setSpacing(5)
        right.addWidget(QLabel('Vector:'));right.addWidget(workspace.vector_sources)
        self.pcr=QRadioButton('Linearize by PCR');self.restriction=QRadioButton('Linearize with restriction enzymes');self.direct=QRadioButton('Use directly as the linearized Vector')
        self.group=QButtonGroup(self)
        for i,button in enumerate((self.pcr,self.restriction,self.direct)):self.group.addButton(button,i);right.addWidget(button)
        self.group.idClicked.connect(self.choose_mode)
        self.pcr_page=QWidget();form=QVBoxLayout(self.pcr_page);form.setContentsMargins(0,0,0,0)
        form.addWidget(QLabel('Amplified region:'));self.region_label=QLabel();self.region_label.setWordWrap(True);form.addWidget(self.region_label)
        note=QLabel('Choose two primers below to amplify this region. Automatic primer design is available in Product.');note.setWordWrap(True);form.addWidget(note)
        self.pcr_page.setMinimumHeight(110)
        right.addWidget(self.pcr_page)
        self.restriction_page=QWidget();cuts=QVBoxLayout(self.restriction_page);cuts.setContentsMargins(0,0,0,0)
        self.operations=[]
        for i,enzyme in enumerate((self.owner._enz1,self.owner._enz2)):
            row=QHBoxLayout();operation=PrimerChoice();operation.addItems(['Cut','Regenerate site','Remove site']);operation.currentIndexChanged.connect((workspace.left_site,workspace.right_site)[i].setCurrentIndex)
            self.operations.append(operation)
            (workspace.left_site,workspace.right_site)[i].currentIndexChanged.connect(operation.setCurrentIndex)
            row.addWidget(operation);row.addWidget(QLabel('with'));row.addWidget(enzyme,1);cuts.addLayout(row)
            enzyme.currentTextChanged.connect(self.enzymes_changed)
        cuts.addWidget(QLabel('Site of insertion:'));self.sites=QListWidget();self.sites.setSelectionMode(QAbstractItemView.ExtendedSelection);self.sites.setMinimumHeight(100)
        self.sites.itemSelectionChanged.connect(self.select_sites);cuts.addWidget(self.sites,1);right.addWidget(self.restriction_page,1)
        orientation=QHBoxLayout();orientation.addWidget(QLabel('Orientation of Vector:'));self.orientation_group=QButtonGroup(self)
        self.orientation_buttons=[]
        for i,text in enumerate(('→','←')):
            button=QToolButton();button.setText(text);button.setCheckable(True);button.setToolTip('Forward' if i==0 else 'Reverse complement');self.orientation_group.addButton(button,i);self.orientation_buttons.append(button);orientation.addWidget(button)
        orientation.addStretch();right.addLayout(orientation);self.orientation_group.idClicked.connect(workspace.vector_orientation.setCurrentIndex)
        workspace.vector_orientation.currentIndexChanged.connect(self.review)
        self.products=PrimerChoice();self.products.hide();self.products.activated.connect(self.select_product);right.addWidget(self.products)
        self.status=QLabel();self.status.setWordWrap(True);self.status.setTextFormat(Qt.PlainText);self.status.setAlignment(Qt.AlignCenter);self.status.setMinimumHeight(100);right.addWidget(self.status,1)
        self.footer_layout=right
        parent.layout().insertWidget(0,self.sidebar)
        for combo in self.sidebar.findChildren(QComboBox):
            combo.setMinimumContentsLength(8);combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon);combo.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed);combo.setMinimumWidth(70)
        for operation in self.operations:operation.setFixedWidth(95);operation.setSizePolicy(QSizePolicy.Fixed,QSizePolicy.Fixed)
        split=workspace.workflow.tabs.widget(0).findChild(QSplitter)
        if split:split.setSizes([650,285])
        self.owner._preparation.currentIndexChanged.connect(self.sync_mode);self.owner._lin_mode.currentIndexChanged.connect(self.sync_mode)
        for c in workspace.cut_choices:c.currentIndexChanged.connect(self.fill_sites)
        theme.subscribe(self.palette_changed);self.palette_changed();self.sync_source();self.sync_mode()

    def palette_changed(self):
        self.status.setStyleSheet('QLabel {background: #4c4522; color: #fff2ae; border: 1px solid #807140; padding: 12px;}' if theme.is_dark() else 'QLabel {background: #ffff91; color: #292916; border: 1px solid #cece92; padding: 12px;}')

    def values(self):
        return dict(self.manual,names=[c.currentText() for c in self.choices],sequences=[s.text() for s in self.sequences],phosphorylated=[p.isChecked() for p in self.phosphates])

    def edited(self,*_):
        if self.loading:return
        self._generated=False;self.manual=self.values();self.manual.pop('sites',None);self._states[self._source_key]=dict(self.manual)
        self.workspace.invalidate();self.timer.start(250)

    def choose_primer(self,which,index):
        sequence=self.choices[which].itemData(index)
        if sequence is not None:self.sequences[which].setText(sequence);self.edited()

    def reverse(self,index):
        text=self.sequences[index].text().strip().upper()
        if set(text)-set('ACGT'):self.status.setText('Use A/C/G/T before reverse complementing.');return
        self.sequences[index].setText(reverse_complement(text));self.edited()

    def active(self):return self.owner._preparation.currentIndex()==1 and any(self.manual.get('sequences',[]))

    def prepared(self):
        source=self.workspace.source()
        if source is None:raise ValueError('Choose a vector source.')
        if source.file_metadata.get('strandedness')=='single':raise ValueError('Choose a double-stranded vector.')
        product,results=prepare_cloning_pcr(source,self.manual)
        if product is None:raise ValueError(f'Choose one of the {len(results)} amplified vector products.')
        if self.workspace.vector_orientation.currentIndex():
            from core.sequence_orientation import orient_sequence
            product=orient_sequence(product,'reverse_complement')
        return product

    def choose_mode(self,index):
        o=self.owner
        if index==0:
            if o._lin_mode.currentIndex() in (1,2):o._lin_mode.setCurrentIndex(0)
            if self.workspace.source() is not None and not self.workspace.source().is_circular:o._lin_mode.setCurrentIndex(4)
            o._preparation.setCurrentIndex(1)
        elif index==1:o._preparation.setCurrentIndex(0);o._lin_mode.setCurrentIndex(1 if o._enz2.currentText()!='(none)' else 2)
        else:o._preparation.setCurrentIndex(0);o._lin_mode.setCurrentIndex(4)
        self.workspace.invalidate();self.sync_mode()

    def sync_mode(self,*_):
        pcr=self.owner._preparation.currentIndex()==1;restriction=not pcr and self.owner._lin_mode.currentIndex() in (1,2)
        (self.pcr if pcr else self.restriction if restriction else self.direct).setChecked(True)
        self.setEnabled(pcr);self.pcr_page.setVisible(pcr);self.restriction_page.setVisible(restriction)
        source=self.workspace.source();self.direct.setEnabled(source is not None and not source.is_circular)
        if not pcr and not restriction and source is not None and source.is_circular:
            self.group.setExclusive(False);self.direct.setChecked(False);self.group.setExclusive(True)
        self.fill_sites();self.review()

    def sync_source(self):
        source=self.workspace.source();signature=content_fingerprint(source) if source is not None else None
        if signature==self._signature:return
        self._signature=signature;key=(reference_hash(source.seq),source.is_circular) if source is not None else None
        if key!=self._source_key:self._source_key=key;self.manual=dict(self._states.get(key,{}));self._generated=False
        self.loading=True
        for i,choice in enumerate(self.choices):
            blocked=choice.blockSignals(True);choice.clear();choice.addItem((self.manual.get('names') or ['',''])[i],None)
            for p in source.primers if source is not None else []:choice.addItem(p.name,p.sequence)
            choice.setCurrentIndex(0);choice.blockSignals(blocked)
            self.sequences[i].setText((self.manual.get('sequences') or ['',''])[i]);self.phosphates[i].setChecked((self.manual.get('phosphorylated') or [False,False])[i])
        self.loading=False;self.fill_sites();self.refresh_enzymes();self.review()

    def refresh_enzymes(self):
        source=self.workspace.source();key=content_fingerprint(source) if source is not None else None
        if key==self._enzyme_key:return
        self._enzyme_key=key
        from restriction.digest import find_sites
        from restriction.enzyme_db import COMMON_ENZYMES
        self._enzyme_sites=sorted((site for name in sorted(COMMON_ENZYMES) for site in find_sites(source.seq,name,source.is_circular,source.chemistry)),key=lambda site:(site.enzyme,site.position)) if source is not None else []
        self.enzyme_table.setRowCount(len(self._enzyme_sites))
        for row,site in enumerate(self._enzyme_sites):
            for column,value in enumerate((site.enzyme,str(site.position+1),str(site.cut_top+1))):self.enzyme_table.setItem(row,column,QTableWidgetItem(value))
        self.workspace.workflow.previews[0].set_enzyme_sites(self._enzyme_sites)

    def select_enzyme(self,row,column):
        if not 0<=row<len(self._enzyme_sites):return
        site=self._enzyme_sites[row];self.owner._enz1.setCurrentText(site.enzyme);self.choose_mode(1)
        self.workspace.cut_choices[0].setCurrentIndex(self.workspace.cut_choices[0].findData(site.cut_top));self.fill_sites();self.workspace.invalidate()
        self.workspace.workflow.previews[0].map.flash(site.cut_top)

    def select_cut_position(self,position):
        for combo in self.workspace.cut_choices[:2 if self.owner._lin_mode.currentIndex()==1 else 1]:
            index=combo.findData(position)
            if index>0:combo.setCurrentIndex(index);self.fill_sites();self.workspace.invalidate();self.review();return
        self.status.setText('Choose the enzyme and exact cut in the site-of-insertion list.')

    def enzymes_changed(self,*_):
        if self.restriction.isChecked():self.owner._lin_mode.setCurrentIndex(1 if self.owner._enz2.currentText()!='(none)' else 2)
        self.workspace._fill_cuts();self.workspace.invalidate();self.fill_sites();self.review()

    def fill_sites(self,*_):
        if self.loading:return
        self.loading=True;self.sites.clear()
        for index,combo in enumerate(self.workspace.cut_choices):
            if index==1 and self.owner._lin_mode.currentIndex()!=1:continue
            for row in range(1,combo.count()):
                item=QListWidgetItem(combo.itemText(row));item.setData(Qt.UserRole,(index,combo.itemData(row)));self.sites.addItem(item);item.setSelected(row==combo.currentIndex())
        self.loading=False

    def select_sites(self):
        if self.loading:return
        self.loading=True
        current=self.sites.currentItem();selected=self.sites.selectedItems()
        for index,combo in enumerate(self.workspace.cut_choices):
            choices=[item for item in selected if item.data(Qt.UserRole)[0]==index]
            chosen=current if current in choices else choices[-1] if choices else None
            for item in choices:
                if item is not chosen:item.setSelected(False)
            combo.setCurrentIndex(combo.findData(chosen.data(Qt.UserRole)[1]) if chosen else 0)
        self.loading=False;self.workspace.invalidate();self.review()

    def select_product(self,index):
        self.manual=self.values();self.manual['sites']=self.products.itemData(index);self._states[self._source_key]=dict(self.manual)
        self.workspace.invalidate();self.review()

    def review(self,*_):
        self.timer.stop();self.products.hide();self.orientation_buttons[self.workspace.vector_orientation.currentIndex()].setChecked(True)
        source=self.workspace.source()
        if source is None:self.status.setText('Choose a vector source.');return
        if not self.pcr.isChecked():
            if not self.restriction.isChecked() and source.is_circular:
                self.status.setText('Choose PCR or restriction enzymes to linearize this circular vector.');return
            try:
                backbone,_,_,_,_=self.workspace._vector();self.status.setText(f'Prepared vector: {len(backbone):,} bp.\n\nReady to preview assembly.')
            except ValueError as error:self.status.setText(str(error))
            return
        if not any(self.manual.get('sequences',[])):
            self.region_label.setText('Select the insertion/replacement on the map.');self.status.setText('Please specify two primers.\n\nFor automatic design, choose overlapping PCR primers in Product.');return
        try:
            product,results=prepare_cloning_pcr(source,self.manual)
            if len(results)>1:
                blocked=self.products.blockSignals(True);self.products.clear();self.products.addItem('Choose amplified vector…',None)
                for p in results:self.products.addItem(f'{p.size:,} bp · {p.f_start+1}–{p.r_end}'+(' · wraps origin' if p.wraps else ''),[p.f_start,p.f_end,p.r_start,p.r_end])
                self.products.setCurrentIndex(max(0,self.products.findData(self.manual.get('sites'))));self.products.blockSignals(blocked);self.products.show()
            if product is None:self.status.setText(f'{len(results)} possible PCR products. Please select the amplified vector.');return
            evidence=product.file_metadata['pcr_review'];f=evidence['forward'];r=evidence['reverse']
            self.region_label.setText(f'{f["start"]+1}–{(r["end"]-1)%len(source)+1}'+(' (across origin)' if evidence['template_span']+f['start']>len(source) else '')+f' · {len(product):,} bp including tails')
            self.status.setText(f'Vector PCR: {len(product):,} bp\n\nBoth primers bind. Primer tails are retained once.\n\nReady to preview assembly.')
        except ValueError as error:self.status.setText(str(error))

    def show_designed(self,pair):
        if any(self.manual.get('sequences',[])) or not self.pcr.isChecked():return
        self.loading=True
        for i,primer in enumerate(pair):self.choices[i].setEditText(primer.name);self.sequences[i].setText(primer.sequence)
        self.loading=False;self._generated=bool(pair)
        if pair:self.status.setText('Overlapping vector primers designed. Edit a sequence to use exact custom oligos.')
