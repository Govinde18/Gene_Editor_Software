"""Compact fragment preparation with primers beside the source preview."""
from PySide6.QtCore import Qt, QTimer, QPoint
from PySide6.QtGui import QPainter,QColor,QPolygon
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QLabel,QComboBox,
    QLineEdit,QCheckBox,QPushButton,QRadioButton,QButtonGroup,QTabWidget,
    QFormLayout,QInputDialog,QSplitter,QSizePolicy,QToolButton,QTableWidget,QTableWidgetItem,QHeaderView)
from core.sequence import Sequence
from core.primers import reverse_complement
from core.cloning_pcr import prepare_cloning_pcr
import ui.theme as theme


def paint_choice(control,event):
    QComboBox.paintEvent(control,event)
    painter=QPainter(control);painter.setPen(Qt.NoPen)
    x=control.width()-13;y=control.height()//2
    painter.setBrush(QColor(theme.c('accent') if control.isEnabled() else theme.c('border')));painter.drawRoundedRect(x-8,y-8,16,16,3,3)
    painter.setBrush(QColor('white'));painter.drawPolygon(QPolygon([QPoint(x-4,y-2),QPoint(x+4,y-2),QPoint(x,y+3)]))


class PrimerChoice(QComboBox):
    def paintEvent(self,event):paint_choice(self,event)


class GibsonFragmentControls(QWidget):
    """The selected fragment's editable oligos, stored with that fragment."""
    def __init__(self,workspace):
        super().__init__()
        self.workspace=workspace;self.owner=workspace.owner;self.editor=self.owner._insert
        self.loading=False;self._products=[];self._generated=False
        self.timer=QTimer(self);self.timer.setSingleShot(True);self.timer.timeout.connect(self.review)
        layout=QVBoxLayout(self);layout.setContentsMargins(10,8,10,8);layout.setSpacing(8)
        self.setStyleSheet('QLineEdit {padding: 3px;} QPushButton {padding: 3px 9px;} QComboBox {padding: 3px 7px;}')
        self.choices=[];self.sequences=[];self.phosphates=[];self.reverse_buttons=[]
        for i,name in enumerate((self.editor.gibson_forward,self.editor.gibson_reverse)):
            header=QHBoxLayout();header.addWidget(QLabel('Primer '+str(i+1)+':'))
            choice=PrimerChoice();choice.setEditable(True);choice.setLineEdit(name)
            choice.setMinimumWidth(140);choice.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed)
            name.setPlaceholderText('<Fragment.FOR>' if i==0 else '<Fragment.REV>')
            header.addWidget(choice,1);header.addStretch(1);layout.addLayout(header)
            row=QHBoxLayout();row.addWidget(QLabel('5′'))
            sequence=QLineEdit();sequence.setFont(theme.mono_font(10));sequence.setMaxLength(300)
            sequence.setAccessibleName('Primer '+str(i+1)+' sequence (5′ to 3′)')
            sequence.setPlaceholderText('Enter primer sequence or choose a saved primer')
            row.addWidget(sequence,1);row.addWidget(QLabel('3′'));layout.addLayout(row)
            bottom=QHBoxLayout();phosphate=QCheckBox('5′ Phosphorylated');bottom.addWidget(phosphate);bottom.addStretch()
            reverse=QPushButton('Reverse Complement');reverse.clicked.connect(lambda checked=False,index=i:self.reverse(index))
            bottom.addWidget(reverse);layout.addLayout(bottom)
            self.choices.append(choice);self.sequences.append(sequence);self.phosphates.append(phosphate);self.reverse_buttons.append(reverse)
            choice.activated.connect(lambda index,which=i:self.choose_primer(which,index))
            name.textEdited.connect(self.edited)
            sequence.textEdited.connect(self.edited);phosphate.toggled.connect(self.edited)
        preview=workspace.workflow.previews[1]
        preview.parentWidget().layout().addWidget(self)
        self.enzyme_page=QWidget();enzyme_layout=QVBoxLayout(self.enzyme_page)
        enzyme_layout.addWidget(QLabel('Common restriction enzymes · double-click a site to select it'))
        self.enzyme_table=QTableWidget(0,3);self.enzyme_table.setHorizontalHeaderLabels(['Enzyme','Site','Cut before base'])
        self.enzyme_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch);self.enzyme_table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.enzyme_table.setSelectionBehavior(QTableWidget.SelectRows);enzyme_layout.addWidget(self.enzyme_table)
        self._enzyme_signature=None;self._enzyme_sites=[]
        preview.views.insertTab(2,self.enzyme_page,'Enzymes')
        preview.views.currentChanged.connect(self.refresh_enzymes)
        self.enzyme_table.cellDoubleClicked.connect(self.select_enzyme)
        # Replace the long source form only for Gibson; the hidden editor stays
        # the shared source/selection model used by all the cloning workflows.
        collection=self.owner._inserts;parent=collection.parentWidget();collection.hide()
        self.sidebar=QWidget();self.sidebar.setFont(theme.ui_font(9));self.sidebar.setStyleSheet('QComboBox, QLineEdit, QSpinBox {padding: 2px 5px;} QPushButton {padding: 3px 7px;}')
        right=QVBoxLayout(self.sidebar);right.setContentsMargins(2,2,2,2);right.setSpacing(5)
        right.addWidget(QLabel('Source of Fragment:'))
        from ui.cloning_panel import _SourceCombo
        class SourceChoice(_SourceCombo):
            def paintEvent(self,event):paint_choice(self,event)
        self.sources=SourceChoice(self.fill_sources);self.sources.activated.connect(self.choose_source);right.addWidget(self.sources)
        self.fragment_toolbar=QWidget();fragment_row=QHBoxLayout(self.fragment_toolbar);fragment_row.setContentsMargins(0,0,0,0);fragment_row.addWidget(workspace.fragment_choice,1)
        for text,callback in (('+',collection.add),('−',collection.remove)):
            button=QToolButton();button.setText(text);button.clicked.connect(callback);fragment_row.addWidget(button)
        menu_button=next((button for button in collection.findChildren(QToolButton) if button.text()=='Fragments'),None)
        if menu_button is not None:fragment_row.addWidget(menu_button)
        right.addWidget(self.fragment_toolbar);workspace.mode.currentIndexChanged.connect(self.multi_mode)
        self.pcr=QRadioButton('Use as a template for PCR');self.direct=QRadioButton('Use directly as the Fragment')
        self.group=QButtonGroup(self);self.group.addButton(self.pcr);self.group.addButton(self.direct)
        self.pcr.setChecked(self.editor.gibson_pcr.isChecked());right.addWidget(self.pcr);right.addWidget(self.direct)
        self.pcr.toggled.connect(self.set_pcr)
        right.addWidget(QLabel('Polymerase for making:'))
        self.polymerase=PrimerChoice();self.polymerase.addItem('Creates Blunt Ends');right.addWidget(self.polymerase)
        self.regions=QTabWidget();region=QWidget();form=QFormLayout(region);form.setContentsMargins(6,6,6,6)
        bounds=QHBoxLayout();bounds.addWidget(self.editor.start);bounds.addWidget(QLabel('to'));bounds.addWidget(self.editor.end)
        form.addRow('Bases:',bounds)
        self.instruction=QLabel('Select the amplified region on the map or sequence. Choose two primers below, or design them in Product.');self.instruction.setWordWrap(True);form.addRow(self.instruction)
        self.regions.addTab(region,'Amplified Region');size=QWidget();size_layout=QVBoxLayout(size);self.size_label=QLabel('No fragment selected');size_layout.addWidget(self.size_label);size_layout.addStretch();self.regions.addTab(size,'Fragment Size (bp)');right.addWidget(self.regions)
        orientation=QHBoxLayout();orientation.addWidget(QLabel('Orientation of Fragment:'));self.editor.orientation.hide()
        self.orientation_buttons=[];self.orientation_group=QButtonGroup(self)
        for i,text in enumerate(('→','←')):
            button=QToolButton();button.setText(text);button.setCheckable(True);button.setToolTip('Forward' if i==0 else 'Reverse complement')
            self.orientation_group.addButton(button,i);orientation.addWidget(button);self.orientation_buttons.append(button)
        self.orientation_group.idClicked.connect(self.editor.orientation.setCurrentIndex)
        orientation.addStretch();right.addLayout(orientation)
        self.products=QComboBox();self.products.setToolTip('Choose a specific PCR product when the primers bind at multiple sites.');self.products.hide();self.products.activated.connect(self.select_product);right.addWidget(self.products)
        self.status=QLabel('Please specify two primers.');self.status.setAlignment(Qt.AlignCenter);self.status.setWordWrap(True);self.status.setMinimumHeight(112);self.status.setTextFormat(Qt.PlainText)
        right.addWidget(self.status,1)
        self.product_footer=QWidget();footer=QVBoxLayout(self.product_footer);footer.setContentsMargins(0,0,0,0)
        product_label=QHBoxLayout();product_label.addWidget(QLabel('Create product:'));self.close_after=QCheckBox('and close this window');self.close_after.setChecked(True);self.close_after.hide();product_label.addWidget(self.close_after);footer.addLayout(product_label)
        self.product_name_layout=footer
        self.product_actions=QHBoxLayout();footer.addLayout(self.product_actions)
        self.cancel=QPushButton('Cancel');self.cancel.clicked.connect(self.cancel_dialog);self.cancel.hide();self.product_actions.addWidget(self.cancel)
        right.addWidget(self.product_footer)
        self.original_footer=next(workspace.workflow.layout().itemAt(i).layout() for i in range(workspace.workflow.layout().count()) if workspace.workflow.layout().itemAt(i).layout() is not None and any(workspace.workflow.layout().itemAt(i).layout().itemAt(j).widget() is workspace.workflow.name for j in range(workspace.workflow.layout().itemAt(i).layout().count())))
        self.original_widgets=[self.original_footer.itemAt(i).widget() for i in range(self.original_footer.count())]
        workspace.workflow.tabs.setStyleSheet('QTabWidget::tab-bar {alignment: center;}')
        workspace.workflow.tabs.currentChanged.connect(self.stage_changed)
        self.stage_changed(workspace.workflow.tabs.currentIndex())
        for combo in self.sidebar.findChildren(QComboBox):
            combo.setMinimumContentsLength(8);combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            combo.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed);combo.setMinimumWidth(70)
        self.regions.setMinimumWidth(0);self.sidebar.setMinimumWidth(0)
        parent.layout().insertWidget(0,self.sidebar)
        workspace.fragment_status.hide()
        preview.views.setCornerWidget(preview.detect_button,Qt.TopRightCorner);preview.detect_button.show()
        split=workspace.workflow.tabs.widget(1).findChild(QSplitter)
        if split:split.setSizes([650,285])
        self.editor.source_changed.connect(self.source_changed)
        self.editor.text.textChanged.connect(self.source_changed)
        self.editor.gibson_pcr.toggled.connect(self.sync_mode)
        collection.selection_changed.connect(self.load)
        collection.structure_changed.connect(self.load)
        self.editor.start.valueChanged.connect(self.region_changed);self.editor.end.valueChanged.connect(self.region_changed)
        self.editor.orientation.currentIndexChanged.connect(self.region_changed)
        theme.subscribe(self.palette_changed);self.palette_changed();self.load()

    def palette_changed(self):
        self.status.setStyleSheet('QLabel {background: #4c4522; color: #fff2ae; border: 1px solid #807140; padding: 12px;}' if theme.is_dark() else 'QLabel {background: #ffff91; color: #292916; border: 1px solid #cece92; padding: 12px;}')

    def stage_changed(self,index):
        workflow=self.workspace.workflow;vector=getattr(self.workspace,'vector_controls',None);active=index==1 or index==0 and vector is not None
        if index==0 and vector is not None:self._place(self.product_footer,vector.footer_layout)
        elif index==1:self._place(self.product_footer,self.sidebar.layout())
        self.product_footer.setVisible(active)
        bar=workflow.layout().itemAt(0).layout()
        if bar is not None:
            for i in range(bar.count()):
                if bar.itemAt(i).widget() is not None:bar.itemAt(i).widget().setVisible(not active)
        if active:
            self._place(workflow.name,self.product_name_layout,index=1)
            self._place(workflow.preview_button,self.product_actions);self._place(workflow.assemble_button,self.product_actions)
            for widget in self.original_widgets:
                if widget not in (workflow.name,workflow.preview_button,workflow.assemble_button):widget.hide()
        else:
            for widget in self.original_widgets:
                self._place(widget,self.original_footer,stretch=1 if widget is workflow.name else 0);widget.show()

    def _place(self,widget,target,index=None,stretch=0):
        """Detach the old layout item explicitly before moving a live control.

        Qt deletes QWidgetItems implicitly during addWidget/setParent moves.
        In repeated PySide windows an exposed item wrapper can then outlive that
        C++ item and alias a newly allocated model. Invalidate it explicitly.
        """
        if target.indexOf(widget)>=0:return
        import shiboken6
        vector=getattr(self.workspace,'vector_controls',None)
        layouts=[self.original_footer,self.product_name_layout,self.product_actions,self.sidebar.layout()]
        if vector is not None:layouts.append(vector.footer_layout)
        for layout in layouts:
            old_index=layout.indexOf(widget)
            if old_index>=0:
                item=layout.takeAt(old_index);shiboken6.delete(item);break
        if index is None:target.addWidget(widget,stretch)
        else:target.insertWidget(index,widget,stretch)

    def cancel_dialog(self):
        from PySide6.QtWidgets import QDialog
        window=self.owner.window()
        if isinstance(window,QDialog):window.reject()

    def data(self):
        item=self.owner._inserts.list.currentItem()
        return dict(item.data(Qt.UserRole) or {}) if item else {}

    def values(self):
        values=dict(self.data().get('gibson_manual_primers') or {})
        values.update(names=[c.currentText() for c in self.choices],sequences=[s.text() for s in self.sequences],phosphorylated=[p.isChecked() for p in self.phosphates])
        return values

    def store(self,values):
        item=self.owner._inserts.list.currentItem()
        if item:
            data=self.data();data['gibson_manual_primers']=values;item.setData(Qt.UserRole,data)

    def edited(self,*_):
        if self.loading:return
        self._generated=False;values=self.values();values.pop('sites',None);self.store(values)
        self.workspace.invalidate();self.timer.start(250)

    def source(self):
        e=self.editor;dna=e._raw_sequence()
        if e._source_sequence is not None and e._source_sequence.seq==dna:return e._source_sequence
        return Sequence(name=e.name.text() or 'Fragment',seq=dna,topology='linear')

    def fill_sources(self):
        self.editor._fill_sources();blocked=self.sources.blockSignals(True);self.sources.clear()
        self.sources.addItem(self.editor.name.text() or 'Choose a source…',None)
        for i in range(1,self.editor.sources.count()):self.sources.addItem(self.editor.sources.itemText(i),self.editor.sources.itemData(i))
        self.sources.addItem('Browse…','browse');self.sources.addItem('Paste DNA…','paste');self.sources.blockSignals(blocked)

    def choose_source(self,index):
        value=self.sources.itemData(index)
        if value=='browse':self.editor._from_file()
        elif value=='paste':
            text,ok=QInputDialog.getMultiLineText(self,'Source of Fragment','Paste DNA or FASTA:')
            if ok and text.strip():self.editor._source_sequence=None;self.editor.text.setPlainText(text);self.editor.source_changed.emit()
        elif isinstance(value,Sequence):
            self.editor.name.setText(value.name);self.editor.text.setPlainText(value.seq);self.editor._source_sequence=value.clone();self.editor.source_changed.emit()
        elif isinstance(value,str):self.editor._load_path(value)
        self.fill_sources()

    def load(self,*_):
        self.timer.stop();self.loading=True;values=self.data().get('gibson_manual_primers') or {}
        source_error=None
        try:source=self.source()
        except ValueError as error:source=Sequence(seq='');source_error=str(error)
        self._generated=False
        for i,c in enumerate(self.choices):
            name=[self.data().get('forward_name',''),self.data().get('reverse_name','')][i]
            blocked=c.blockSignals(True);name_blocked=c.lineEdit().blockSignals(True);c.clear();c.addItem(name or '',None)
            for p in source.primers:c.addItem(p.name,p.sequence)
            c.setCurrentIndex(0);c.blockSignals(blocked);c.lineEdit().blockSignals(name_blocked)
            self.sequences[i].setText((values.get('sequences') or ['',''])[i]);self.phosphates[i].setChecked((values.get('phosphorylated') or [False,False])[i])
        self.loading=False;self.fill_sources();self.sync_mode();self.region_changed();self.review();self.refresh_enzymes()
        if source_error:self.status.setText(source_error)
        self.multi_mode()

    def multi_mode(self,*_):
        self.fragment_toolbar.setVisible(self.workspace.mode.currentIndex()!=0 or self.owner._inserts.list.count()>1)

    def source_changed(self,*_):
        if self.owner._inserts._loading:return
        # Keep entered oligos but discard a site choice against old source DNA.
        values=dict(self.data().get('gibson_manual_primers') or {}) if self._generated else self.values()
        values.pop('sites',None);self.store(values);self.load()

    def region_changed(self,*_):
        e=self.editor
        try:n=len(e.sequence())
        except ValueError:n=0
        self.size_label.setText(f'{n:,} bp selected'+('\nPCR size includes primer tails.' if self.pcr.isChecked() else ''))
        self.orientation_buttons[e.orientation.currentIndex()].setChecked(True)

    def set_pcr(self,enabled):
        self.editor.gibson_pcr.setChecked(enabled);self.sync_mode();self.review()

    def sync_mode(self,*_):
        enabled=self.editor.gibson_pcr.isChecked();blocked=self.pcr.blockSignals(True);self.pcr.setChecked(enabled);self.direct.setChecked(not enabled);self.pcr.blockSignals(blocked)
        self.setEnabled(enabled);self.polymerase.setEnabled(enabled);self.regions.setTabText(0,'Amplified Region' if enabled else 'Fragment Region')

    def choose_primer(self,which,index):
        sequence=self.choices[which].itemData(index)
        if sequence is not None:self.sequences[which].setText(sequence);self.edited()

    def reverse(self,index):
        text=self.sequences[index].text().strip().upper()
        if set(text)-set('ACGT'):self.status.setText('Use A/C/G/T before reverse complementing.');return
        self.sequences[index].setText(reverse_complement(text));self.edited()

    def select_product(self,index):
        values=self.values();values['sites']=self.products.itemData(index);self.store(values);self.workspace.invalidate();self.review()

    def review(self):
        self.timer.stop();self.products.hide()
        if not self.editor.gibson_pcr.isChecked():self.status.setText('Use directly as the fragment. Terminal overlaps will be checked during assembly.');return
        values=self.values()
        if self._generated:self.status.setText('Overlapping primers designed. Edit a sequence to use an exact custom oligo.');return
        if not any(values['sequences']):self.status.setText('Please specify two primers.\n\nFor automatic design, choose overlapping PCR primers in the Product tab.');return
        try:
            product,results=prepare_cloning_pcr(self.source(),values);self._products=results
            if len(results)>1:
                blocked=self.products.blockSignals(True);self.products.clear();self.products.addItem('Choose amplified product…',None)
                for p in results:self.products.addItem(f'{p.size:,} bp · {p.f_start+1}–{p.r_end}'+(' · wraps origin' if p.wraps else ''),[p.f_start,p.f_end,p.r_start,p.r_end])
                index=self.products.findData(values.get('sites'));self.products.setCurrentIndex(max(0,index));self.products.blockSignals(blocked);self.products.show()
            if product is None:self.status.setText(f'{len(results)} possible PCR products. Please select the amplified product.');return
            evidence=product.file_metadata['pcr_review'];sites=evidence['binding_evidence']
            e=self.editor;template=self.source();a=evidence['forward']['start']+1;b=(evidence['reverse']['end']-1)%len(template)+1
            for control,value in ((e.start,a),(e.end,b)):
                blocked=control.blockSignals(True);control.setValue(value);control.blockSignals(blocked)
            self.owner._inserts._store()
            self.size_label.setText(f'{len(product):,} bp\nIncluding both primer tails.')
            self.status.setText(f'PCR fragment: {len(product):,} bp\n\nPrimer 1 and Primer 2 bind.\n5′ tails: {len(sites[0]["prefix"])} / {len(sites[1]["prefix"])} nt\n\nReady to preview assembly.')
            self.workspace.workflow.refresh_sources()
        except ValueError as error:self.status.setText(str(error))

    def show_designed(self,pair):
        if any((self.data().get('gibson_manual_primers') or {}).get('sequences',[])):return
        self.loading=True
        for control,primer in zip(self.sequences,pair):control.setText(primer.sequence)
        self.loading=False;self._generated=bool(pair);self.review()

    def refresh_enzymes(self,*_):
        preview=self.workspace.workflow.previews[1]
        from core.compatibility import content_fingerprint
        from restriction.digest import find_sites
        from restriction.enzyme_db import COMMON_ENZYMES
        try:source=self.source()
        except ValueError as error:self.enzyme_table.setRowCount(0);self.status.setText(str(error));return
        signature=content_fingerprint(source)
        if signature==self._enzyme_signature:return
        self._enzyme_signature=signature
        self._enzyme_sites=sorted((site for enzyme in sorted(COMMON_ENZYMES) for site in find_sites(source.seq,enzyme,source.is_circular,source.chemistry)),key=lambda site:(site.enzyme,site.position))
        self.enzyme_table.setRowCount(len(self._enzyme_sites))
        for row,site in enumerate(self._enzyme_sites):
            for col,value in enumerate((site.enzyme,str(site.position+1),str(site.cut_top+1))):self.enzyme_table.setItem(row,col,QTableWidgetItem(value))
        preview.set_enzyme_sites(self._enzyme_sites)

    def select_enzyme(self,row,column):
        if not 0<=row<len(self._enzyme_sites):return
        site=self._enzyme_sites[row];source=self.source();start=site.position;end=start+len(site.recognition)
        if end>len(source):ranges=[(start,len(source)),(0,end-len(source))]
        else:ranges=[(start,end)]
        self.workspace.workflow.previews[1].focus_ranges(ranges)
