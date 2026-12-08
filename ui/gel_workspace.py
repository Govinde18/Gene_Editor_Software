"""Source-aware agarose gel workspace: lane → preparation → annotated preview."""
from copy import deepcopy
import json
from pathlib import Path
from PySide6.QtCore import Qt,QTimer,Signal,QRectF,QPointF
from PySide6.QtGui import QPainter,QColor,QPen
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QSplitter,QLabel,QComboBox,
    QPushButton,QSpinBox,QDoubleSpinBox,QTreeWidget,QTreeWidgetItem,QLineEdit,QFormLayout,
    QDialog,QDialogButtonBox,QFileDialog,QApplication,QCheckBox,QMenu,QInputDialog,QMessageBox,QSlider)
from core.gel_simulation import (DEFAULT_CONDITIONS,empty_lane,source_snapshot,validate_scene,
    estimated_migration_mm,PLASMID_FORMS,plasmid_forms)
from ui.gel_panel import GelCanvas,LADDERS
from ui.analysis_job import AnalysisJob
from ui.cloning_preview import CloningPreview
import ui.theme as theme


class GelLaneCanvas(GelCanvas):
    lane_clicked=Signal(int)
    band_clicked=Signal(int,int)
    record_clicked=Signal(int,int)

    def __init__(self,parent=None):
        super().__init__(parent);self.conditions=dict(DEFAULT_CONDITIONS);self.selected_lane=0
        self.selected_band=None;self.selected_record=None;self.band_records=[];self.inverted=False;self._hits=[];self._lane_hits=[]
        self.setMinimumSize(285,250);self.setMouseTracking(True)

    def distance(self,bp,mobility_factor=1.0):
        if self.calibration:
            from core.gel_calibration import migration_mm
            distance=migration_mm(bp,self.calibration)
            return None if distance is None else distance*mobility_factor
        return estimated_migration_mm(bp,self.conditions)*mobility_factor

    def band_y(self,bp,mobility_factor=1.0):
        value=self.distance(bp,mobility_factor)
        length=(self.calibration['conditions'] if self.calibration else self.conditions)['gel_length_mm']
        return None if value is None else 35+(self.height()-63)*value/length

    def paintEvent(self,event):
        p=QPainter(self);p.setRenderHint(QPainter.Antialiasing)
        w,h=self.width(),self.height();left,right,top,bottom=58,w-8,35,h-28
        bg='#ffffff' if self.inverted else '#333333';fg='#252525' if self.inverted else '#f0f0f0'
        p.fillRect(self.rect(),QColor(bg));p.setFont(theme.ui_font(8));self._hits=[];self._lane_hits=[]
        rows=[('MW',self.ladder_sizes())]+self.lanes;pitch=(right-left)/max(1,len(rows));bandwidth=max(3,min(30,pitch*.72))
        for index,(name,sizes) in enumerate(rows):
            cx=left+pitch*(index+.5);rect=QRectF(cx-pitch/2,3,pitch,bottom-3);self._lane_hits.append(rect)
            if index-1==self.selected_lane:
                p.fillRect(rect,QColor(20,120,230,22));p.setPen(QPen(QColor('#1685e6'),1));p.setBrush(QColor('#1677e6'));p.drawRoundedRect(QRectF(cx-9,3,18,17),4,4)
            p.setPen(QColor(fg));p.drawText(QRectF(cx-pitch/2,3,pitch,18),Qt.AlignCenter,'MW' if index==0 else str(index))
            p.setPen(QPen(QColor('#999999'),.8));p.setBrush(QColor('#eeeeee' if self.inverted else '#171717'))
            p.drawRoundedRect(QRectF(cx-bandwidth/2,top-9,bandwidth,4),1,1)
            records=self.band_records[index-1] if index>0 and index-1<len(self.band_records) else [dict(size=size) for size in sizes]
            groups={}
            for j,band in enumerate(records):
                key=(band['size'],band.get('conformation','linear'),band.get('mobility_factor',1))
                if key in groups:groups[key][2]+=1
                else:groups[key]=[band,j,1]
            total=sum(b.get('weight',b['size']) for b in records) or 1
            for (size,form,factor),(band,record_index,count) in groups.items():
                y=self.band_y(size,factor)
                if y is None or not top<=y<=bottom:continue
                mass=.55 if index==0 else min(.95,.3+.65*band.get('weight',size)*count/total*2)
                value=round(255*(1-mass)) if self.inverted else round(100+155*mass)
                p.setPen(Qt.NoPen);p.setBrush(QColor(value,value,value));p.drawRoundedRect(QRectF(cx-bandwidth/2,y-1.4,bandwidth,2.8),.7,.7)
                hit=QRectF(cx-bandwidth/2-2,y-4,bandwidth+4,8);self._hits.append((hit,index-1,record_index,band))
                if index-1==self.selected_lane and record_index==self.selected_record:
                    p.setBrush(Qt.NoBrush);p.setPen(QPen(QColor('#1685e6'),1.5));p.drawRect(hit)
        # Keep labels off the gel and preserve exact band positions with leaders.
        previous=top-12;p.setFont(theme.ui_font(7))
        for size in sorted(set(self.ladder_sizes()),reverse=True):
            y=self.band_y(size)
            if y is None or not top<=y<=bottom:continue
            label_y=max(y,previous+11)
            if label_y>bottom:continue
            previous=label_y;p.setPen(QColor(fg));p.drawText(QRectF(0,label_y-7,left-17,13),Qt.AlignRight|Qt.AlignVCenter,f'{size:,}')
            p.setPen(QPen(QColor('#999999'),.6));p.drawLine(QPointF(left-15,label_y),QPointF(left-3,y))
        p.setPen(QColor(fg));p.drawText(QRectF(0,3,left-16,18),Qt.AlignRight|Qt.AlignVCenter,'bp')
        has_forms=any(b.get('illustrative') for bands in self.band_records for b in bands)
        p.setFont(theme.ui_font(7));p.drawText(QRectF(0,h-20,w,18),Qt.AlignCenter,'Plasmid forms: illustrative migration' if has_forms else 'Measured migration' if self.calibration else 'Estimated linear dsDNA migration')

    def mousePressEvent(self,event):
        if event.button()!=Qt.LeftButton:return super().mousePressEvent(event)
        candidates=[(abs(event.position().y()-r.center().y()),lane,j,b['size']) for r,lane,j,b in self._hits if r.contains(event.position())]
        if candidates:
            _,lane,j,size=min(candidates);self.lane_clicked.emit(lane);self.record_clicked.emit(lane,j);self.band_clicked.emit(lane,size);return
        for index,rect in enumerate(self._lane_hits):
            if rect.contains(event.position()):self.lane_clicked.emit(index-1);return

    def mouseMoveEvent(self,event):
        hits=[(lane,b) for rect,lane,j,b in self._hits if rect.contains(event.position())]
        self.setToolTip('\n'.join(('MW' if lane<0 else f'Lane {lane+1}')+f": {b['size']:,} bp"+(' · '+b['form_label']+' (illustrative position)' if b.get('form_label') else '') for lane,b in hits))
        super().mouseMoveEvent(event)


class GelWorkspace(QWidget):
    def __init__(self,core,parent=None):
        super().__init__(parent);self.core=core;self.sources=[];self._source_objects=[]
        self.lane_settings=[empty_lane() for _ in range(9)];self.results=[];self.selected=0
        self._loading=False;self._pending=None;self._dirty=False;self._job_key=None;self._wired_viewer=None
        self._timer=QTimer(self);self._timer.setSingleShot(True);self._timer.setInterval(280);self._timer.timeout.connect(self.calculate)
        self.job=AnalysisJob(self);self.job.succeeded.connect(self._completed);self.job.failed.connect(self._failed)
        layout=QVBoxLayout(self);layout.setContentsMargins(6,6,6,6)
        toolbar=QHBoxLayout()
        for name,slot in [('Open Gel…',self.load),('Save Gel…',self.save),('Add DNA…',self.import_source),('Gel Properties…',self.properties),('Export…',self.export)]:
            button=QPushButton(name);button.clicked.connect(slot);toolbar.addWidget(button)
        toolbar.addStretch();self.cancel=QPushButton('Stop');self.cancel.clicked.connect(self.stop);toolbar.addWidget(self.cancel);self.cancel.hide()
        layout.addLayout(toolbar);split=QSplitter(Qt.Horizontal);layout.addWidget(split,1)
        left=QWidget();ll=QVBoxLayout(left);ll.setContentsMargins(0,0,0,0);ll.setSpacing(5)
        self.canvas=GelLaneCanvas();self.canvas.lane_clicked.connect(self.select_lane);self.canvas.record_clicked.connect(self._clicked_record)
        gelrow=QHBoxLayout();gelrow.setSpacing(3);gelrow.addWidget(self.canvas,1)
        self.run_slider=QSlider(Qt.Vertical);self.run_slider.setRange(1,240);self.run_slider.setInvertedAppearance(True);self.run_slider.setValue(60)
        self.run_slider.setToolTip('Electrophoresis time: 60 min. Move down to run longer.');self.run_slider.setMaximumWidth(18);self.run_slider.valueChanged.connect(self._time_changed);gelrow.addWidget(self.run_slider);ll.addLayout(gelrow,5)
        row=QHBoxLayout();self.lane_count=QSpinBox();self.lane_count.setRange(2,27);self.lane_count.setValue(10);self.lane_count.setToolTip('Total lanes, including MW');row.addWidget(self.lane_count);row.addWidget(QLabel('lanes'))
        row.addStretch();self.agarose=QDoubleSpinBox();self.agarose.setRange(.5,4);self.agarose.setSingleStep(.1);self.agarose.setDecimals(1);self.agarose.setValue(1);row.addWidget(self.agarose);row.addWidget(QLabel('% agarose'));ll.addLayout(row)
        self.ladder=QComboBox();self.ladder.addItems(LADDERS);self.ladder.setToolTip('Molecular weight marker');ll.addWidget(self.ladder)
        self.tree=QTreeWidget();self.tree.setHeaderHidden(True);self.tree.setMinimumHeight(140);self.tree.itemClicked.connect(self._tree_clicked);self.tree.itemActivated.connect(self._tree_clicked);ll.addWidget(self.tree,3)
        buttons=QHBoxLayout()
        for name,slot in [('Duplicate',self.duplicate),('Clear',self.clear),('↑',lambda:self.move(-1)),('↓',lambda:self.move(1))]:
            button=QPushButton(name);button.setToolTip({'↑':'Move selected lane up','↓':'Move selected lane down'}.get(name,name+' selected lane'));button.clicked.connect(slot);buttons.addWidget(button)
        ll.addLayout(buttons);split.addWidget(left)
        right=QWidget();rl=QVBoxLayout(right);rl.setContentsMargins(6,0,0,0)
        row=QHBoxLayout();self.lane_label=QLabel('Lane 1:');row.addWidget(self.lane_label)
        self.source=QComboBox();self.source.setMinimumContentsLength(18);self.source.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon);row.addWidget(self.source,1)
        self.mode=QComboBox();self.mode.addItem('cut with','digest');self.mode.addItem('amplified by PCR','pcr');self.mode.addItem('uncut','uncut');self.mode.addItem('Plasmid isolation','isolation');self.mode.addItem('manual fragment sizes','manual');row.addWidget(self.mode);rl.addLayout(row)
        self.forms_button=QPushButton('Plasmid Forms…');self.forms_button.clicked.connect(self.edit_forms);rl.addWidget(self.forms_button,0,Qt.AlignLeft)
        self.enzyme_page=QWidget();erow=QHBoxLayout(self.enzyme_page);erow.setContentsMargins(0,0,0,0);self.enzymes=[]
        from restriction.enzyme_db import ENZYME_DB
        for i in range(4):
            combo=QComboBox();combo.setEditable(True);combo.setInsertPolicy(QComboBox.NoInsert);combo.addItem('');combo.addItems(sorted(ENZYME_DB,key=str.lower));combo.setMinimumContentsLength(8);combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            combo.setToolTip('Restriction enzyme '+str(i+1));combo.currentTextChanged.connect(self._edited);self.enzymes.append(combo);erow.addWidget(combo,1)
            if i<3:erow.addWidget(QLabel('+'))
        rl.addWidget(self.enzyme_page);self.apply=QPushButton('Apply Enzymes to All Lanes');self.apply.clicked.connect(self.apply_all);rl.addWidget(self.apply,0,Qt.AlignLeft)
        self.manual=QLineEdit();self.manual.setPlaceholderText('Fragment sizes in bp, comma-separated');self.manual.textChanged.connect(self._edited);rl.addWidget(self.manual)
        self.preview=CloningPreview(coordinate_input=False);rl.addWidget(self.preview,1)
        self.enzyme_tree=QTreeWidget();self.enzyme_tree.setHeaderLabels(['Restriction enzyme','Cut position (bp)']);self.enzyme_tree.itemClicked.connect(self._enzyme_row)
        self.preview.views.insertTab(2,self.enzyme_tree,'Enzymes')
        self.preview.map.preparation_picking=True;self.preview.map.primer_pick_requested.connect(self._pick_primer);self.preview.map.enzyme_pick_requested.connect(self._pick_enzyme)
        self.preview.primers.cellClicked.connect(self._pick_primer_row);self.preview.map.feature_clicked.connect(self._pick_map_primer);self.preview.views.currentChanged.connect(self._wire_viewer)
        self.primer_page=QWidget();pl=QVBoxLayout(self.primer_page);pl.setContentsMargins(0,4,0,0);self.primer_combos=[];self.primer_edits=[]
        for i in range(2):
            row=QHBoxLayout();row.addWidget(QLabel(f'Primer {i+1}:'));combo=QComboBox();row.addWidget(combo,1);pl.addLayout(row)
            line=QHBoxLayout();line.addWidget(QLabel('5′'));edit=QLineEdit();edit.setFont(theme.mono_font(10));edit.setPlaceholderText('Ordered sequence, including any 5′ tail');line.addWidget(edit,1);line.addWidget(QLabel('3′'));pl.addLayout(line)
            combo.currentIndexChanged.connect(lambda index,side=i:self._saved_primer(side,index));edit.textChanged.connect(self._edited)
            self.primer_combos.append(combo);self.primer_edits.append(edit)
        rl.addWidget(self.primer_page);self.status=QLabel();self.status.setTextFormat(Qt.PlainText);self.status.setWordWrap(True);rl.addWidget(self.status)
        self.migration_status=QLabel();self.migration_status.setWordWrap(True);self.migration_status.setProperty('role','dim');rl.addWidget(self.migration_status)
        split.addWidget(right);split.setSizes([330,850]);split.setStretchFactor(1,1)
        self.source.currentIndexChanged.connect(self._source_changed);self.mode.currentIndexChanged.connect(self._edited)
        self.lane_count.valueChanged.connect(self._resize);self.agarose.valueChanged.connect(self._agarose_changed);self.ladder.currentTextChanged.connect(self._ladder_changed)
        self.canvas.setContextMenuPolicy(Qt.CustomContextMenu);self.canvas.customContextMenuRequested.connect(self._canvas_menu)
        for event in ('sequence_loaded','sequence_edited','features_changed','primers_changed'):
            core.subscribe(event,self._core_changed)
        self.refresh_sources();self.select_lane(0);self._refresh_migration()

    def _core_changed(self,*_):
        if self.isVisible():self.refresh_sources();self.schedule()

    def showEvent(self,event):
        super().showEvent(event);self.refresh_sources();self.schedule()

    def refresh_sources(self):
        window=self.window();engines=[self.core]
        tabs=getattr(window,'_tabs',None)
        if tabs is not None:
            engines+=[getattr(tabs.widget(i),'core',None) for i in range(tabs.count())]
        for engine in engines:
            sequence=getattr(engine,'sequence',None)
            if sequence is None or not len(sequence):continue
            try:snapshot=source_snapshot(sequence)
            except (ValueError,TypeError,KeyError,AttributeError):continue
            index=next((i for i,s in enumerate(self._source_objects) if s is sequence),None)
            if index is None:
                if len(self.sources)>=30:continue
                self.sources.append(snapshot);self._source_objects.append(sequence)
                if len(self.sources)==1 and self.lane_settings[0]['source'] is None:self.lane_settings[0]['source']=0
            elif self.sources[index]!=snapshot:self.sources[index]=snapshot;self.results=[]
        self._refresh_source_combo()

    def _refresh_source_combo(self):
        self.source.blockSignals(True);self.source.clear();self.source.addItem('Choose DNA…',None)
        for i,source in enumerate(self.sources):self.source.addItem(f"{source['name']} ({len(source['seq']):,} bp)",i)
        if 0<=self.selected<len(self.lane_settings):self.source.setCurrentIndex((self.lane_settings[self.selected].get('source') or 0)+1 if self.lane_settings[self.selected].get('source') is not None else 0)
        self.source.blockSignals(False)

    def select_lane(self,index):
        if not -1<=index<len(self.lane_settings):return
        self.selected=index;self.canvas.selected_lane=index;self.canvas.selected_band=None;self.canvas.selected_record=None;self.canvas.update()
        self._loading=True
        try:
            active=index>=0;self.lane_label.setText(f'Lane {index+1}:' if active else 'MW:')
            for widget in (self.source,self.mode):widget.setEnabled(active)
            lane=self.lane_settings[index] if active else empty_lane()
            self.source.setCurrentIndex(lane['source']+1 if lane['source'] is not None else 0);self.mode.setCurrentIndex(max(0,self.mode.findData(lane['mode'])))
            for combo,name in zip(self.enzymes,lane.get('enzymes',[])+['']*4):combo.setCurrentText(name)
            self.manual.setText(lane.get('manual_text','') if lane.get('invalid_manual') else ', '.join(map(str,lane.get('sizes',[]))))
            source=self.sources[lane['source']] if lane['source'] is not None else None
            for side,(combo,edit) in enumerate(zip(self.primer_combos,self.primer_edits)):
                combo.clear();combo.addItem('Custom primer',None)
                for p in (source or {}).get('primers',[]):combo.addItem(p['name'],p)
                dna=lane.get('primers',['',''])[side];edit.setText(dna)
                match=next((j for j in range(1,combo.count()) if combo.itemData(j)['sequence']==dna),0);combo.setCurrentIndex(match)
            model=self._source_objects[lane['source']] if lane['source'] is not None else None
            if model is None and source is not None:
                from core.sequence import Sequence
                model=Sequence.from_dict(source)
            self.preview.map.set_sequence(model);self.preview.sync_source();self._display_result()
        finally:self._loading=False
        self._show_controls();self._select_tree(index)

    def _show_controls(self):
        mode=self.mode.currentData();active=self.selected>=0
        lane=self.lane_settings[self.selected] if active else empty_lane();source=self.sources[lane['source']] if lane['source'] is not None else None
        self.forms_button.setVisible(active and source is not None and source['topology']=='circular' and (mode in ('uncut','isolation') or mode=='digest' and not lane.get('enzymes')))
        self.enzyme_page.setVisible(active and mode=='digest');self.primer_page.setVisible(active and mode=='pcr');self.manual.setVisible(active and mode=='manual')
        self.apply.setVisible(active and mode in ('digest','pcr'));self.apply.setText('Apply Primers to All Lanes' if mode=='pcr' else 'Apply Enzymes to All Lanes')

    def _source_changed(self,*_):
        if self._loading or self.selected<0:return
        lane=self.lane_settings[self.selected];lane['source']=self.source.currentData()
        if lane['mode']=='digest' and not lane.get('enzymes'):lane['mode']='uncut'
        self.select_lane(self.selected);self.schedule()

    def _edited(self,*_):
        if self._loading or self.selected<0:return
        lane=self.lane_settings[self.selected];lane['mode']=self.mode.currentData();lane['enzymes']=[c.currentText().strip() for c in self.enzymes if c.currentText().strip()]
        lane['primers']=[e.text() for e in self.primer_edits]
        for combo,dna in zip(self.primer_combos,lane['primers']):
            record=combo.currentData()
            if record and ''.join(dna.split()).upper()!=record['sequence'].upper():
                combo.blockSignals(True);combo.setCurrentIndex(0);combo.blockSignals(False)
        lane['primer_names']=[c.currentText() if c.currentIndex()>0 else f'Primer {i+1}' for i,c in enumerate(self.primer_combos)]
        if lane['mode']=='manual':
            try:
                lane['sizes']=[int(v.strip()) for v in self.manual.text().split(',') if v.strip()];lane['name']='Manual';lane.pop('invalid_manual',None);lane.pop('manual_text',None)
            except ValueError:
                lane['invalid_manual']=True;lane['manual_text']=self.manual.text();self._timer.stop();self._invalidate();self.status.setText('Enter whole-number fragment sizes separated by commas.');return
        self._show_controls();self.schedule()

    def _invalidate(self):
        self.job.cancel();self._job_key=None;self.results=[];self.canvas.band_records=[];self.canvas.set_lanes([('',[]) for _ in self.lane_settings]);self.preview.set_enzyme_sites([]);self._refresh_tree()

    def schedule(self):
        self._dirty=True;self._invalidate();self.status.setText('Updating lane preparations…');self._timer.start()

    def _key(self):return json.dumps([self.sources,self.lane_settings],sort_keys=True)

    def calculate(self):
        self._timer.stop();self._job_key=self._key();self.cancel.show()
        self.job.start('gel_preview',sources=deepcopy(self.sources),lanes=deepcopy(self.lane_settings))

    def _completed(self,result):
        self.cancel.hide()
        if self._job_key!=self._key():return
        self.results=result;self.canvas.band_records=[r['bands'] for r in result];self.canvas.set_lanes([(r['name'],[b['size'] for b in r['bands']]) for r in result]);self._refresh_tree();self._display_result();self._refresh_migration()

    def _failed(self,message):self.cancel.hide();self._job_key=None;self.status.setText(message)

    def stop(self):self._timer.stop();self._invalidate();self.cancel.hide();self.status.setText('Calculation stopped. Change lane settings to run again.')

    def _display_result(self):
        from restriction.digest import CutSite
        result=self.results[self.selected] if 0<=self.selected<len(self.results) else None
        self.status.setText(result['note'] if result else ('Select MW marker below the gel.' if self.selected<0 else 'Choose the source and preparation for this lane.'))
        sites=result.get('preview_sites',result.get('sites',[])) if result else []
        self.preview.set_enzyme_sites([CutSite(**s) for s in sites])
        self.enzyme_tree.clear()
        for site in sorted(sites,key=lambda s:(s['enzyme'],s['cut_top'])):
            item=QTreeWidgetItem([site['enzyme'],f"{site['cut_top']+1:,}"]);item.setData(0,Qt.UserRole,site['enzyme']);self.enzyme_tree.addTopLevelItem(item)
        self.enzyme_tree.setToolTip('Common enzyme sites plus selected cutters. Click to digest; Shift-click adds another enzyme (up to four). The editable enzyme selectors include the full catalogue.')

    def _enzyme_row(self,item,*_):self._pick_enzyme(item.data(0,Qt.UserRole),QApplication.keyboardModifiers())

    def _refresh_tree(self):
        self.tree.clear();mw=QTreeWidgetItem(['MW: '+self.ladder.currentText()]);mw.setData(0,Qt.UserRole,(-1,None));self.tree.addTopLevelItem(mw)
        for i,lane in enumerate(self.lane_settings):
            result=self.results[i] if i<len(self.results) else None
            source=self.sources[lane['source']] if lane['source'] is not None else None
            item=QTreeWidgetItem([f"{i+1}: "+(source['name'] if source else lane.get('name','Empty'))]);item.setData(0,Qt.UserRole,(i,None));self.tree.addTopLevelItem(item)
            if result:
                description=' + '.join(lane.get('enzymes',[])) if lane['mode']=='digest' else ' + '.join(lane.get('primer_names',[])) if lane['mode']=='pcr' else lane['mode'].title()
                detail=QTreeWidgetItem([description]);detail.setData(0,Qt.UserRole,(i,None));item.addChild(detail)
                for j,band in enumerate(result['bands']):
                    child=QTreeWidgetItem([f"{j+1}.  {band['size']:,} bp"+(' · '+band['form_label'] if band.get('form_label') else '')]);child.setData(0,Qt.UserRole,(i,j));child.setToolTip(0,'True DNA length. Click to highlight its template region. Plasmid-form positions and brightness are illustrative; co-migrating products share a band.');detail.addChild(child)
                if not result['bands'] and source:
                    child=QTreeWidgetItem([result['note']]);child.setData(0,Qt.UserRole,(i,None));child.setToolTip(0,result['note']);detail.addChild(child)
                detail.setExpanded(True)
            item.setExpanded(i==self.selected)
        self._select_tree(self.selected)

    def _select_tree(self,index):
        item=self.tree.topLevelItem(index+1)
        if item is not None:self.tree.setCurrentItem(item);item.setExpanded(True)

    def _tree_clicked(self,item,*_):
        data=item.data(0,Qt.UserRole)
        if data is None:return
        lane,band=data;self.select_lane(lane)
        if band is not None:self._focus_band(lane,band)

    def select_band(self,lane,size):
        if lane<0:self.select_lane(-1);return
        matches=[i for i,b in enumerate(self.results[lane]['bands']) if b['size']==size] if lane<len(self.results) else []
        if matches:self._focus_band(lane,matches[0])

    def _clicked_record(self,lane,index):
        if 0<=lane<len(self.results) and 0<=index<len(self.results[lane]['bands']):self._focus_band(lane,index)

    def _focus_band(self,lane,index):
        band=self.results[lane]['bands'][index];self.canvas.selected_band=band['size'];self.canvas.selected_record=index;self.canvas.update()
        self.preview._selected_primer=None;self.preview.map.set_selection_parts(band['ranges']);self.preview.sync_source()
        self.status.setText(f"{band['size']:,} bp · "+(band['form_label']+' · ' if band.get('form_label') else '')+self.results[lane]['note'])

    def _saved_primer(self,side,index):
        if self._loading:return
        record=self.primer_combos[side].itemData(index)
        if record:self.primer_edits[side].setText(record['sequence'])

    def _pick_primer_row(self,row,*_):self._pick_primer(self.preview._primer_record(row))

    def _pick_enzyme(self,names,modifiers):
        if self.selected<0 or self.mode.currentData()!='digest':return
        from restriction.enzyme_db import ENZYME_DB
        selected=list(self.lane_settings[self.selected]['enzymes']) if modifiers & Qt.ShiftModifier else []
        for name in names.split(', '):
            if name in ENZYME_DB and name not in selected and len(selected)<4:selected.append(name)
        self.lane_settings[self.selected]['enzymes']=selected;self.select_lane(self.selected);self.schedule()

    def _pick_map_primer(self,feature):
        if feature is not None and hasattr(feature,'sequence'):self._pick_primer(getattr(feature,'_original',feature))

    def _pick_primer(self,primer):
        if primer is None or self.selected<0 or self.mode.currentData()!='pcr':return
        side=0 if primer.strand>=0 else 1
        combo=self.primer_combos[side]
        for i in range(1,combo.count()):
            if combo.itemData(i)['sequence']==primer.sequence:combo.setCurrentIndex(i);self.primer_edits[side].setText(primer.sequence);return
        self.primer_edits[side].setText(primer.sequence)

    def _wire_viewer(self,*_):
        viewer=self.preview.viewer
        if viewer is not None and viewer is not self._wired_viewer:self._wired_viewer=viewer;viewer.primer_selected.connect(self._pick_primer)

    def apply_all(self):
        if self.selected<0:return
        current=self.lane_settings[self.selected];keys=['mode','primers','primer_names'] if current['mode']=='pcr' else ['mode','enzymes']
        for lane in self.lane_settings:
            if lane['source'] is not None:
                for key in keys:lane[key]=deepcopy(current[key])
        self.schedule()

    def duplicate(self):
        if self.selected<0:return
        if len(self.lane_settings)>=26:self.status.setText('Maximum 26 sample lanes.');return
        self.lane_settings.insert(self.selected+1,deepcopy(self.lane_settings[self.selected]));self._sync_count();self.select_lane(self.selected+1);self.schedule()

    def clear(self):
        if self.selected<0:return
        self.lane_settings[self.selected]=empty_lane();self.select_lane(self.selected);self.schedule()

    def move(self,delta):
        other=self.selected+delta
        if self.selected<0 or not 0<=other<len(self.lane_settings):return
        self.lane_settings[self.selected],self.lane_settings[other]=self.lane_settings[other],self.lane_settings[self.selected]
        self.select_lane(other);self.schedule()

    def _sync_count(self):self.lane_count.blockSignals(True);self.lane_count.setValue(len(self.lane_settings)+1);self.lane_count.blockSignals(False)

    def _resize(self,count):
        wanted=count-1
        if wanted<len(self.lane_settings) and any(l['source'] is not None or l.get('sizes') for l in self.lane_settings[wanted:]):
            if QMessageBox.question(self,'Remove lanes?','Remove the populated lanes beyond the new lane count?')!=QMessageBox.Yes:self._sync_count();return
        self.lane_settings=(self.lane_settings+[empty_lane() for _ in range(wanted)])[:wanted]
        self.select_lane(min(max(0,self.selected),wanted-1));self.schedule()

    def _agarose_changed(self,value):
        if self.canvas.calibration:return
        self.canvas.conditions['agarose_percent']=value;self.canvas.update();self._dirty=True;self._refresh_migration()

    def edit_forms(self):
        if self.selected<0:return
        lane=self.lane_settings[self.selected];settings=plasmid_forms(lane)
        dialog=QDialog(self);dialog.setWindowTitle('Plasmid Forms — Illustrative Display');layout=QVBoxLayout(dialog)
        note=QLabel('Typical order: supercoiled faster than linear; nicked/open circular slower. Buffer, agarose, field, dye and superhelicity can change this order. These adjustable display ratios and relative brightness values are illustrative, not fitted measurements or predicted isolation yields. All labels retain true DNA length.');note.setWordWrap(True);layout.addWidget(note)
        header=QHBoxLayout();header.addWidget(QLabel('Form'),2);header.addWidget(QLabel('Mobility vs linear'),1);header.addWidget(QLabel('Relative brightness'),1);layout.addLayout(header)
        controls={}
        for name,label in PLASMID_FORMS.items():
            row=QHBoxLayout();box=QCheckBox(label);box.setChecked(settings[name]['enabled']);row.addWidget(box,2)
            mobility=QDoubleSpinBox();mobility.setDecimals(2);mobility.setRange(.1,3);mobility.setSingleStep(.05);mobility.setValue(settings[name]['mobility']);mobility.setEnabled(name!='linear');row.addWidget(mobility,1)
            weight=QDoubleSpinBox();weight.setRange(.1,1000);weight.setValue(settings[name]['weight']);row.addWidget(weight,1);layout.addLayout(row);controls[name]=(box,mobility,weight)
            box.setToolTip('Choose forms for Plasmid isolation. Uncut shows only the supercoiled form, regardless of these checkboxes.')
        message=QLabel();layout.addWidget(message)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel|QDialogButtonBox.RestoreDefaults);layout.addWidget(buttons)
        def reset():
            from core.gel_simulation import DEFAULT_PLASMID_FORMS
            for name,(box,mobility,weight) in controls.items():
                s=DEFAULT_PLASMID_FORMS[name];box.setChecked(s['enabled']);mobility.setValue(s['mobility']);weight.setValue(s['weight'])
        buttons.button(QDialogButtonBox.RestoreDefaults).clicked.connect(reset);buttons.rejected.connect(dialog.reject)
        def accept():
            proposed={name:dict(enabled=box.isChecked(),mobility=mobility.value(),weight=weight.value()) for name,(box,mobility,weight) in controls.items()}
            try:plasmid_forms(dict(plasmid_forms=proposed))
            except ValueError as exc:message.setText(str(exc));return
            lane['plasmid_forms']=proposed;dialog.accept();self.schedule()
        buttons.accepted.connect(accept);dialog.resize(650,380);dialog.exec()

    def _time_changed(self,value):
        if self.canvas.calibration:return
        self.canvas.conditions['run_minutes']=value;self._dirty=True;self._refresh_migration()

    def _ladder_changed(self,name):
        if name=='Custom':
            text,ok=QInputDialog.getText(self,'Custom DNA ladder','Linear DNA sizes in bp, separated by commas:',text=', '.join(map(str,self.canvas.custom_ladder or LADDERS['Custom'])))
            if ok:
                try:
                    sizes=[int(v.strip()) for v in text.split(',') if v.strip()]
                    if not 1<=len(sizes)<=200 or any(not 1<=s<=100_000_000 for s in sizes):raise ValueError()
                    self.canvas.custom_ladder=sorted(sizes,reverse=True)
                except ValueError:self.status.setText('Use 1–200 whole-number ladder sizes.');return
        else:self.canvas.custom_ladder=None
        self.canvas.ladder_name=name;self.canvas.update();self._refresh_tree();self._dirty=True

    def _refresh_migration(self):
        calibration=self.canvas.calibration;c=calibration['conditions'] if calibration else self.canvas.conditions
        self.agarose.blockSignals(True);self.agarose.setValue(c['agarose_percent']);self.agarose.blockSignals(False);self.agarose.setEnabled(not bool(calibration))
        self.run_slider.blockSignals(True);self.run_slider.setValue(round(c['run_minutes']));self.run_slider.blockSignals(False);self.run_slider.setEnabled(not bool(calibration));self.run_slider.setToolTip(f"Electrophoresis time: {c['run_minutes']:g} min. Move down to run longer.")
        text=f"{c['buffer']} · {c['field_v_cm']:g} V/cm · {c['run_minutes']:g} min · {c['gel_length_mm']:g} mm. "
        if calibration:text+='Measured linear standards: '+calibration['source']+'. Outside measured size range: not plotted.'
        else:text+='Published linear-DNA mobility estimate.'
        if any(b.get('illustrative') for r in self.results for b in r['bands']):text+=' Plasmid forms use adjustable illustrative mobility ratios; they are not experimentally calibrated or predicted sample fractions.'
        off=unknown=0
        for result in self.results:
            for band in result['bands']:
                distance=self.canvas.distance(band['size'],band.get('mobility_factor',1))
                if distance is None:unknown+=1
                elif distance>c['gel_length_mm']:off+=1
        if off or unknown:text+=f' {off} product(s) past the gel; {unknown} outside calibration.'
        if not calibration and (c['agarose_percent']>1.3 or c['field_v_cm']>5 or c['field_v_cm']<.71):text+=' Conditions extend beyond the cited study range; use calibration for quantitative comparison.'
        self.migration_status.setText(text);self.canvas.update()

    def properties(self):
        previous_calibration=deepcopy(self.canvas.calibration)
        dialog=QDialog(self);dialog.setWindowTitle('Agarose Gel Properties');form=QFormLayout(dialog)
        fields={};c=self.canvas.conditions
        for key,label,low,high in [('field_v_cm','Electric field (V/cm)',.1,10),('run_minutes','Run time (min)',1,240),('gel_length_mm','Usable gel length (mm)',20,300)]:
            widget=QDoubleSpinBox();widget.setRange(low,high);widget.setValue(c[key]);fields[key]=widget;form.addRow(label,widget)
        buffer=QComboBox();buffer.addItems(['TAE','TBE','SB']);buffer.setCurrentText(c['buffer']);form.addRow('Buffer',buffer)
        note=QLabel('Buffer is recorded. No universal buffer correction or supercoiled-DNA mobility is assumed. Use measured standards for a particular gel.');note.setWordWrap(True);form.addRow(note)
        measured=QPushButton('Measured Standards / Calibration…');form.addRow(measured)
        def calibration():
            from ui.gel_workbench import GelWorkbench
            work=GelWorkbench([],self);work.canvas.calibration=self.canvas.calibration;work.edit_calibration()
            self.canvas.calibration=work.canvas.calibration;work.deleteLater();self._refresh_migration();self._dirty=True
        measured.clicked.connect(calibration)
        load_curve=QPushButton('Load Measured Calibration…');form.addRow(load_curve)
        def load_calibration():
            from core.gel_calibration import load_calibration
            path,_=QFileDialog.getOpenFileName(dialog,'Open measured standards','','Calibration (*.json)')
            if path:
                try:self.canvas.calibration=load_calibration(path);self._refresh_migration()
                except (OSError,ValueError,TypeError) as exc:note.setText(str(exc))
        load_curve.clicked.connect(load_calibration)
        estimate=QPushButton('Use Published Estimate');estimate.clicked.connect(lambda:(setattr(self.canvas,'calibration',None),self._refresh_migration()));form.addRow(estimate)
        buttons=QDialogButtonBox(QDialogButtonBox.Ok|QDialogButtonBox.Cancel);buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);form.addRow(buttons)
        if dialog.exec():
            self.canvas.conditions.update({key:widget.value() for key,widget in fields.items()});self.canvas.conditions['buffer']=buffer.currentText();self._dirty=True;self._refresh_migration()
        else:self.canvas.calibration=previous_calibration;self._refresh_migration()

    def import_source(self):
        path,_=QFileDialog.getOpenFileName(self,'Add DNA source','','DNA (*.gge *.dna *.gb *.gbk *.fasta *.fa)')
        if not path:return
        try:
            from core.engine import CoreEngine
            if len(self.sources)>=30:raise ValueError('Maximum 30 source documents.')
            sequence=CoreEngine.parse_file(path);self.sources.append(source_snapshot(sequence));self._source_objects.append(None);self._refresh_source_combo();self.source.setCurrentIndex(len(self.sources))
        except (OSError,ValueError,TypeError,KeyError) as exc:self.status.setText(str(exc))

    def configuration(self):
        return validate_scene(dict(format='gge-gel',version=2,sources=self.sources,lane_settings=self.lane_settings,
            conditions=self.canvas.conditions,ladder=self.canvas.ladder_sizes(),ladder_name=self.ladder.currentText(),calibration=self.canvas.calibration,inverted=self.canvas.inverted))

    def save(self):
        try:data=self.configuration()
        except (ValueError,TypeError) as exc:self.status.setText(str(exc));return
        path,_=QFileDialog.getSaveFileName(self,'Save gel workspace','Untitled.ggegel','Gel workspace (*.ggegel)')
        if path:
            from core.protein import _atomic_text
            try:_atomic_text(path,json.dumps(data,indent=2));self._dirty=False;self.status.setText('Saved gel settings and annotated DNA snapshots. Results are recalculated when reopened.')
            except OSError as exc:self.status.setText(str(exc))

    def restore(self,data):
        if data.get('version')==1:
            from core.gel_calibration import validate_gel
            old=validate_gel(data);data=dict(format='gge-gel',version=2,sources=[],lane_settings=[dict(empty_lane(),mode='manual',name=name,sizes=sizes) for name,sizes in old['lanes']] or [empty_lane()],conditions=dict(DEFAULT_CONDITIONS),ladder=old['ladder'],ladder_name=old.get('ladder_name','Custom'),calibration=old.get('calibration'))
        data=validate_scene(data);self.stop();self.sources=data['sources'];self._source_objects=[None]*len(self.sources);self.lane_settings=data['lane_settings'];self.selected=0
        self.canvas.conditions=data['conditions'];self.canvas.calibration=data.get('calibration');self.canvas.inverted=bool(data.get('inverted',False))
        self.canvas.custom_ladder=data['ladder'];self.canvas.ladder_name='Custom';self.ladder.blockSignals(True);self.ladder.setCurrentText('Custom');self.ladder.blockSignals(False)
        name=data.get('ladder_name')
        if name in LADDERS and LADDERS[name]==data['ladder']:
            self.canvas.ladder_name=name;self.canvas.custom_ladder=None;self.ladder.blockSignals(True);self.ladder.setCurrentText(name);self.ladder.blockSignals(False)
        self._sync_count();self._refresh_source_combo();self.select_lane(0);self._refresh_migration();self.schedule()

    def load(self):
        path,_=QFileDialog.getOpenFileName(self,'Open gel workspace','','Gel workspace (*.ggegel *.json)')
        if not path:return
        if self._dirty and any(lane['source'] is not None or lane.get('sizes') for lane in self.lane_settings):
            if QMessageBox.question(self,'Open another gel?','Replace the current gel workspace? Save it first if you want to keep these settings.')!=QMessageBox.Yes:return
        try:
            if Path(path).stat().st_size>12_000_000:raise ValueError('Gel workspace exceeds 12 MB')
            self.restore(json.loads(Path(path).read_text(encoding='utf-8')))
        except (OSError,ValueError,TypeError,KeyError,AttributeError) as exc:self.status.setText(str(exc))

    def fragment_text(self):
        rows=['Lane\tDNA\tPreparation\tSize (bp)\tTemplate regions (1-based)\tForm\tIllustrative mobility ratio\tNotes']
        for i,result in enumerate(self.results):
            for band in result['bands'] or [dict(size='',ranges=[])]:
                values=[i+1,result['name'],self.lane_settings[i]['mode'],band['size'],', '.join(f'{a+1}..{b}' for a,b in band['ranges']),band.get('form_label','Linear'),band.get('mobility_factor',''),result['note']]
                rows.append('\t'.join(str(value).replace('\t',' ').replace('\n',' ') for value in values))
        return '\n'.join(rows)

    def _canvas_menu(self,position):
        menu=QMenu(self);menu.addAction('Copy Gel Image',lambda:QApplication.clipboard().setPixmap(self.canvas.render_pixmap()))
        invert=menu.addAction('Inverted Gel');invert.setCheckable(True);invert.setChecked(self.canvas.inverted);invert.toggled.connect(lambda checked:(setattr(self.canvas,'inverted',checked),self.canvas.update()))
        menu.addAction('Copy Fragment List',lambda:QApplication.clipboard().setText(self.fragment_text()));menu.addAction('Export Gel…',self.export);menu.addAction('Gel Properties…',self.properties);menu.exec(self.canvas.mapToGlobal(position))

    def export(self):
        from ui.publication_export import PublicationExportDialog
        PublicationExportDialog(self.canvas,None,self).exec()
