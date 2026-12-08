"""Staged cloning workspace with live source maps and an explicit product step."""
from PySide6.QtWidgets import (QWidget,QVBoxLayout,QHBoxLayout,QTabWidget,QSplitter,
    QScrollArea,QLabel,QLineEdit,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QComboBox,QSizePolicy,QSpinBox,QApplication)
from PySide6.QtCore import Qt,QEvent
import sys
from core.sequence import Sequence
from ui.map_widget import MapCanvas
import ui.theme as theme


class CloningWorkflow(QWidget):
    def _navigation_key(self,event,apply=False):
        key=event.key();mods=event.modifiers();kind=None;index=None;direction=None
        if mods==(Qt.ControlModifier|Qt.ShiftModifier):
            # Real Windows keys report @ / { / } while QTest's logical keys
            # report 2 / [ / ]. Preserve the physical chord on both paths.
            native=event.nativeVirtualKey()
            if sys.platform=='win32' and 0x31<=native<=0x39:key=native
            if key==Qt.Key_BraceLeft:key=Qt.Key_BracketLeft
            elif key==Qt.Key_BraceRight:key=Qt.Key_BracketRight
        if mods==Qt.ControlModifier:
            if Qt.Key_1<=key<=Qt.Key_6:kind='view';index=key-Qt.Key_1
            elif key in (Qt.Key_BracketLeft,Qt.Key_BracketRight):kind='view';direction=-1 if key==Qt.Key_BracketLeft else 1
        elif mods==(Qt.ControlModifier|Qt.ShiftModifier):
            if Qt.Key_1<=key<=Qt.Key_9:kind='construct';index=key-Qt.Key_1
            elif key in (Qt.Key_BracketLeft,Qt.Key_BracketRight):kind='construct';direction=-1 if key==Qt.Key_BracketLeft else 1
        if kind is None:return False
        if not apply:return True
        if kind=='construct':
            tabs=self.tabs
            visible=[i for i in range(tabs.count()) if tabs.isTabVisible(i) and tabs.isTabEnabled(i)]
            if not visible:return True
            position=visible.index(tabs.currentIndex()) if tabs.currentIndex() in visible else 0
            target=visible[(position+direction)%len(visible)] if direction is not None else visible[index] if index<len(visible) else -1
        else:
            page=self.tabs.currentIndex()
            if not 0<=page<len(self.previews):return True
            tabs=self.previews[page].views
            if direction is not None:target=(tabs.currentIndex()+direction)%tabs.count()
            else:
                label=('Map','Sequence','Enzymes','Features','Primers','History')[index]
                target=next((i for i in range(tabs.count()) if tabs.tabText(i).split(' (',1)[0]==label),-1)
        if 0<=target<tabs.count():
            tabs.setCurrentIndex(target)
            if kind=='view':
                preview=self.previews[self.tabs.currentIndex()]
                if tabs.tabText(target)=='Sequence' and preview.viewer is not None:preview.viewer.canvas().setFocus()
                elif tabs.tabText(target)=='Map':preview.map.setFocus()
                elif tabs.tabText(target).startswith('Features'):preview.features.setFocus()
                elif tabs.tabText(target).startswith('Primers'):preview.primers.setFocus()
        return True

    def event(self,event):
        if event.type()==QEvent.ShortcutOverride and (self._navigation_key(event) or self._sequence_command(event)):
            event.accept();return True
        return super().event(event)

    def keyPressEvent(self,event):
        if self._sequence_command(event,apply=True):event.accept();return
        if self._navigation_key(event,apply=True):event.accept();return
        super().keyPressEvent(event)

    def _sequence_command(self,event,apply=False):
        key=event.key();mods=event.modifiers();control=Qt.ControlModifier;command=None
        if key==Qt.Key_F:
            command={control:'DNA',control|Qt.ShiftModifier:'Annotations',control|Qt.AltModifier:'Protein'}.get(mods)
        elif key==Qt.Key_G and mods==control:command='goto'
        elif key in (Qt.Key_Period,Qt.Key_Greater) and mods==(control|Qt.ShiftModifier):command='range'
        elif key in (Qt.Key_Z,Qt.Key_Equal) and mods==(control|Qt.AltModifier):command='focus'
        if command is None:return False
        if apply:
            preview=self.previews[self.tabs.currentIndex()];preview.views.setCurrentIndex(1);viewer=preview.viewer
            if command=='goto':viewer._goto.setFocus();viewer._goto.selectAll()
            elif command=='range':viewer.select_coordinates()
            elif command=='focus':viewer.focus_region()
            else:viewer._search_mode.setCurrentText(command);viewer.focus_find()
        return True

    def __init__(self, owner, old_layout, vector_items, fragment_items, product_items, calculate_button):
        super().__init__()
        self.owner=owner;self._maps=[];self.previews=[]
        self._product=None;self._report="";self._junction_review=None;self._preview_source=None;self._preview_source_inputs=None;self._product_hash=None;self._preview_primer_records=None;self._primer_addition_notice=False
        # Keep the existing, tested controls but replace the long single form.
        while old_layout.count():old_layout.takeAt(0)
        old_layout.addWidget(self)
        layout=QVBoxLayout(self);layout.setContentsMargins(4,4,4,4)
        self.tabs=QTabWidget();self.tabs.setDocumentMode(True);self.tabs.setProperty('role','workflowTabs');self.tabs.tabBar().setExpanding(False);layout.addWidget(self.tabs,1)
        self.vector_map=self._page("Vector",vector_items) if vector_items else None
        if self.vector_map is not None:
            self.previews[0].detect_button.show();self.previews[0].detect_features_requested.connect(self.detect_vector_features)
        self.fragment_map=self._page("Fragments" if hasattr(owner,"_table") else "Fragment",fragment_items)
        self.product_map=self._page("Product",product_items,product=True)
        if hasattr(owner,"_insert"):
            self.fragment_map.region_selected.connect(self._select_fragment)
            self.fragment_map.feature_clicked.connect(lambda feature:self._select_feature(feature,False))
        if self.vector_map is not None and hasattr(owner,"_lin_mode"):
            self.vector_map.position_clicked.connect(self._select_opening)
            self.vector_map.region_selected.connect(self._select_replacement)
            self.vector_map.feature_clicked.connect(lambda feature:self._select_feature(feature,True))
        row=QHBoxLayout();row.addWidget(QLabel("Product name:"))
        self.name=QLineEdit();self.name.setPlaceholderText("Name the assembled product");row.addWidget(self.name,1)
        self.preview_button=QPushButton("Preview Product");self.preview_button.clicked.connect(self.preview)
        self.assemble_button=QPushButton('Clone' if type(owner).__name__ in ('RestrictionTab','TATab','GatewayTab','TOPOTab','InFusionTab') else 'Assemble');self.assemble_button.setProperty("primary","true")
        self.assemble_button.setEnabled(False);self.assemble_button.clicked.connect(self.assemble)
        row.addWidget(self.preview_button);row.addWidget(self.assemble_button);layout.addLayout(row)
        self.guide_button=QPushButton("Cloning Guide…")
        self.guide_button.clicked.connect(self._show_guide)
        row.insertWidget(0,self.guide_button)
        self.status=QLabel("Choose the vector and fragment(s), then preview the product.");self.status.setWordWrap(True)
        layout.addWidget(self.status)
        calculate_button.hide()
        self._wire_inputs()
        core=getattr(owner,"core",None)
        if core:
            events=('sequence_loaded','sequence_edited','features_changed')
            for event in events:core.subscribe(event,self._reference_changed)
            core.subscribe('primers_changed',self._primer_reference_changed)
            callback=self._reference_changed
            primer_callback=self._primer_reference_changed
            self.destroyed.connect(lambda *_:[core.unsubscribe(event,callback) for event in events]+[core.unsubscribe('primers_changed',primer_callback)])
        self.refresh_sources()

    def detect_vector_features(self):
        from ui.feature_library_dialog import FeatureLibraryDialog
        core=getattr(self.owner,'core',None)
        external=hasattr(self.owner,'gibson') and self.owner.gibson.vector is not None
        if external:
            from core.engine import CoreEngine
            core=CoreEngine();core.set_sequence(self.owner.gibson.vector)
        if core is None or core.sequence is None:return
        dialog=FeatureLibraryDialog(core,parent=self,auto_detect=True)
        dialog.position_requested.connect(self.previews[0].map.flash)
        try:dialog.exec()
        finally:dialog.cleanup();dialog.deleteLater()
        if external:self.owner.gibson.vector=core.sequence;self.invalidate()
        self.refresh_sources()

    def _show_guide(self):
        from pathlib import Path
        import sys
        from PySide6.QtWidgets import QDialog,QTextBrowser,QDialogButtonBox
        base=Path(getattr(sys,"_MEIPASS",Path(__file__).resolve().parent.parent))
        dialog=QDialog(self);dialog.setWindowTitle("Cloning Workflow Guide");dialog.resize(850,700)
        layout=QVBoxLayout(dialog);browser=QTextBrowser();browser.setOpenExternalLinks(True)
        try:
            guide=(base/"docs/CLONING_GUIDE.md").read_text(encoding="utf-8")
            extra=base/"docs/MOLECULAR_GUIDE.md"
            if extra.is_file():guide+='\n\n---\n\n'+extra.read_text(encoding="utf-8")
            browser.setMarkdown(guide)
        except OSError:browser.setPlainText("Cloning guide is unavailable in this build. See the project docs folder.")
        layout.addWidget(browser)
        buttons=QDialogButtonBox(QDialogButtonBox.Close);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
        dialog.exec()

    def _page(self,title,items,product=False):
        page=QWidget();layout=QVBoxLayout(page);layout.setContentsMargins(0,4,0,0)
        split=QSplitter(Qt.Horizontal)
        visual=QWidget();vl=QVBoxLayout(visual);vl.setContentsMargins(0,0,0,0)
        from ui.cloning_preview import CloningPreview
        source=getattr(self.owner,'_insert',None)
        coordinates=not product and (hasattr(self.owner,'_lin_mode') if title=='Vector' else source is not None and source.start.isEnabled() and source.end.isEnabled())
        preview=CloningPreview(coordinate_input=coordinates,product=product,origin_input=title=='Fragment');self.previews.append(preview);canvas=preview.map;vl.addWidget(preview,1)
        self._maps.append(canvas)
        if product:
            self.junctions=QTableWidget(0,4);self.junctions.setHorizontalHeaderLabels(["Left fragment","Right fragment","Shared homology / end","Product boundary"])
            self.junctions.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
            self.junctions.setEditTriggers(QTableWidget.NoEditTriggers)
            self.junctions.setMaximumHeight(160);self.junctions.setMinimumHeight(100)
            self.junctions.setSelectionBehavior(QTableWidget.SelectRows);self.junctions.setSelectionMode(QTableWidget.SingleSelection);self.junctions.itemSelectionChanged.connect(self.show_junction)
            review_row=QHBoxLayout();self.previous_junction=QPushButton('Previous');self.next_junction=QPushButton('Next');self.copy_junction=QPushButton('Copy Junction')
            self.previous_junction.clicked.connect(lambda:self.step_junction(-1));self.next_junction.clicked.connect(lambda:self.step_junction(1));self.copy_junction.clicked.connect(self.copy_selected_junction)
            for button in (self.previous_junction,self.next_junction,self.copy_junction):button.setEnabled(False);review_row.addWidget(button)
            review_row.addWidget(QLabel('Flank:'));self.junction_flank=QSpinBox();self.junction_flank.setRange(5,100);self.junction_flank.setValue(20);self.junction_flank.setSuffix(' bp');self.junction_flank.valueChanged.connect(self.show_junction);review_row.addWidget(self.junction_flank);review_row.addStretch();vl.addLayout(review_row)
            vl.addWidget(self.junctions)
        split.addWidget(visual)
        controls=QWidget();cl=QVBoxLayout(controls);cl.setContentsMargins(8,4,8,4)
        for item in items:
            if isinstance(item,QWidget):cl.addWidget(item)
            else:cl.addLayout(item)
        # Long menu choices must not force the whole control pane wider than
        # its viewport. The selected text can elide; the popup retains it all.
        for combo in controls.findChildren(QComboBox):
            combo.setMinimumContentsLength(10)
            combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            combo.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Fixed)
            combo.setMinimumWidth(90)
        cl.addStretch()
        from ui.form_wheel_guard import protect_form_wheels
        protect_form_wheels(controls)
        scroll=QScrollArea();scroll.setWidgetResizable(True);scroll.setFrameShape(QScrollArea.NoFrame);scroll.setWidget(controls)
        scroll.setMinimumWidth(280);split.addWidget(scroll);split.setChildrenCollapsible(False);split.setSizes([620,400])
        for table in split.findChildren(QTableWidget):
            table.horizontalHeader().setTextElideMode(Qt.ElideRight)
            table.setHorizontalScrollMode(QTableWidget.ScrollPerPixel)
            for column in range(table.columnCount()):
                heading=table.horizontalHeaderItem(column)
                if heading is not None and not heading.toolTip():heading.setToolTip(heading.text())
        layout.addWidget(split,1);self.tabs.addTab(page,title)
        return canvas

    def _wire_inputs(self):
        from PySide6.QtWidgets import QTextEdit,QComboBox,QSpinBox,QDoubleSpinBox,QCheckBox
        # Only source/parameter controls invalidate calculations. Product naming
        # is a final presentation choice, not an edit to the molecular inputs.
        def inputs(cls):return [control for control in self.findChildren(cls) if not any(preview.isAncestorOf(control) for preview in self.previews)]
        for control in inputs(QLineEdit):
            if control is not self.name and not self.junction_flank.isAncestorOf(control):control.textChanged.connect(self.invalidate)
        for control in inputs(QTextEdit):
            if not control.isReadOnly():control.textChanged.connect(self.invalidate)
        for control in inputs(QComboBox):control.currentTextChanged.connect(self.invalidate)
        for cls in (QSpinBox,QDoubleSpinBox):
            for control in inputs(cls):
                if control is not self.junction_flank:control.valueChanged.connect(self.invalidate)
        for control in inputs(QCheckBox):control.toggled.connect(self.invalidate)
        source=getattr(self.owner,'_insert',None)
        if source is not None and not hasattr(self.owner,'_inserts'):source.source_changed.connect(self.invalidate)
        table=getattr(self.owner,"_table",None)
        if table is not None:table.itemChanged.connect(self.invalidate);table.model().rowsRemoved.connect(self.invalidate)

    def _reference_changed(self,*_):
        if len(_)>1 and getattr(_[1],'kind',None)=='primer':
            self._primer_reference_changed();return
        if self._product is not None and self._preview_source==self._source_state():
            self.refresh_sources();return
        self.invalidate()
        source=self.owner.gibson.source() if hasattr(self.owner,'gibson') else getattr(getattr(self.owner,'core',None),'sequence',None)
        if hasattr(self.owner,'_vec_info') and source is not None:
            self.owner._vec_info.setText(f'{source.name} · {len(source):,} bp · {source.topology} · {len(source.features)} features')

    def _primer_reference_changed(self,*_):
        # Homology products now copy primer records. Existing copied records must
        # still match; pure additions can keep the DNA plan with an explicit
        # snapshot notice, preserving the Add Designed Primers/Undo workflow.
        if self._product is not None:
            if self._preview_source_inputs!=self._source_state(ignore_primers=True):
                self.invalidate();return
            if self._preview_primer_records is not None:
                current=self._primer_annotation_state()
                if len(current)!=len(self._preview_primer_records) or any(baseline-records for baseline,records in zip(self._preview_primer_records,current)):
                    self.invalidate();self.status.setText('Source primer records were edited or removed. Preview again to refresh copied product annotations.');return
                if current!=self._preview_primer_records:
                    self.status.setText('DNA plan remains ready. Primer records were added; preview again to include them in copied product annotations.')
                    self._primer_addition_notice=True
                elif self._primer_addition_notice:
                    self.status.setText('Primer records match the preview again; DNA plan remains ready.')
                    self._primer_addition_notice=False
            self._preview_source=self._source_state()
        self.refresh_sources()

    def invalidate(self,*_):
        if hasattr(self.owner,'_invalidate_extra_preview'):self.owner._invalidate_extra_preview()
        gibson=getattr(self.owner,'gibson',None)
        if gibson is not None:
            gibson.plan=None;gibson.prepared.setRowCount(0);gibson.inspect_button.setEnabled(False);gibson.open_primers.setEnabled(False);gibson.diagram.set_plan(None);gibson._fragment_status()
            gibson._overlay_cache.clear()
        self._product=None;self._report="";self.owner._last=None
        self._junction_review=None;self._preview_source=None;self._preview_source_inputs=None;self._product_hash=None;self._preview_primer_records=None;self._primer_addition_notice=False
        for button in (self.previous_junction,self.next_junction,self.copy_junction):button.setEnabled(False)
        self.owner._designed=[]
        self.owner._planned_primers=[];self.owner._primer_contexts=[]
        self.owner._junction_data=[]
        self.owner._result.clear()
        for name in ("_primers","_ends"):
            table=getattr(self.owner,name,None)
            if table is not None:table.setRowCount(0)
        if hasattr(self.owner,"_primer_add"):self.owner._primer_add.setEnabled(False)
        if hasattr(self.owner,"_primer_export"):self.owner._primer_export.setEnabled(False)
        if hasattr(self.owner,"_primer_details"):self.owner._primer_details.setEnabled(False)
        self.assemble_button.setEnabled(False)
        self.product_map.set_sequence(None)
        self.junctions.setRowCount(0)
        if hasattr(self.owner,"_show_btn"):self.owner._show_btn.setEnabled(False)
        self.status.setText("Inputs changed. Preview the product again before assembly.")
        self.refresh_sources()

    def _source_models(self):
        sources=[];core=getattr(self.owner,'core',None)
        golden=getattr(self.owner,'golden',None)
        if golden is not None:sources.append(golden.source())
        if core is not None:sources.append(self.owner.gibson.source() if hasattr(self.owner,'gibson') else core.sequence)
        collection=getattr(self.owner,'_inserts',None)
        if collection is not None:
            collection._store()
            sources.extend(collection.list.item(i).data(Qt.UserRole).get('source') for i in range(collection.list.count()))
        else:
            insert=getattr(self.owner,'_insert',None)
            if insert is not None:sources.append(insert._source_sequence)
        return tuple(sources)

    def _source_state(self,ignore_primers=False):
        from core.compatibility import content_fingerprint
        return tuple(content_fingerprint(s,ignore_primers=ignore_primers) if s is not None else None for s in self._source_models())

    def _primer_annotation_state(self):
        from collections import Counter
        import json
        # Tm cache and display preferences do not change an ordered oligo or site.
        return tuple(Counter(json.dumps({key:value for key,value in p.to_dict().items() if key not in ('tm','visible','color')},sort_keys=True) for p in source.primers) if source is not None else Counter() for source in self._source_models())

    def _current_preview(self):
        from core.workspace_state import reference_hash
        if self._product is None:return False
        from core.assembly_junctions import read_junctions
        try:changed_junctions=read_junctions(self._product)!=self._junction_review
        except ValueError:changed_junctions=True
        if changed_junctions or self._preview_source!=self._source_state() or reference_hash(self._product.seq)!=self._product_hash:
            self.invalidate();self.status.setText('A source or the product changed. Preview again before navigating or assembling.');return False
        return True

    def show_junction(self,*_):
        if not self._current_preview() or self._junction_review is None:return
        row=self.junctions.currentRow()
        if not 0<=row<len(self._junction_review['junctions']):return
        from core.assembly_junctions import junction_context
        try:context=junction_context(self._product,row,self.junction_flank.value())
        except ValueError as error:self.status.setText(str(error));return
        self.tabs.setCurrentIndex(self.tabs.count()-1);self.previews[-1].focus_ranges(context['ranges'])
        self.status.setText(context['text'].splitlines()[0]+' — '+context['text'].splitlines()[1]+'. Selected flanking bases in Sequence view.')

    def step_junction(self,direction):
        if not self._current_preview() or self._junction_review is None:return
        count=len(self._junction_review['junctions'])
        if not count:return
        row=self.junctions.currentRow();target=(0 if direction>0 else count-1) if row<0 else (row+direction)%count
        self.junctions.selectRow(target)

    def copy_selected_junction(self):
        if not self._current_preview() or self._junction_review is None:return
        row=self.junctions.currentRow()
        if not 0<=row<len(self._junction_review['junctions']):self.status.setText('Choose a junction row to copy its context.');return
        from core.assembly_junctions import junction_context
        try:context=junction_context(self._product,row,self.junction_flank.value())
        except ValueError as error:self.status.setText(str(error));return
        QApplication.clipboard().setText(context['text'])

    def refresh_sources(self):
        core=getattr(self.owner,"core",None)
        if self.vector_map is not None:
            sequence=self.owner.gibson.source() if hasattr(self.owner,'gibson') else core.sequence if core else None
            golden=getattr(self.owner,'golden',None)
            if golden is not None:sequence=golden.source()
            if golden is not None:sequence=self.owner._gg_source_overlay(sequence,vector=True)
            if hasattr(self.owner,'gibson'):sequence=self.owner.gibson.source_overlay(sequence,vector=True)
            if self.vector_map.sequence is not sequence:self.vector_map.set_sequence(sequence)
            else:self.vector_map.update()
            evidence=getattr(sequence,'_gge_vector_pcr',None)
            if evidence is not None:
                start=evidence['forward']['start'];end=start+evidence['template_span'];n=len(sequence)
                self.vector_map.set_selection_parts([(start,min(end,n))]+([(0,end-n)] if end>n else []))
            elif hasattr(self.owner,"_lin_mode") and self.owner._lin_mode.currentIndex()==3:
                self.vector_map.set_selection(self.owner._replace_start.value()-1,self.owner._replace_end.value())
        source=getattr(self.owner,"_insert",None)
        if source:
            try:
                seq=source._raw_sequence()
                donor=source._source_sequence
                existing=self.fragment_map.sequence
                model=(donor if donor and donor.seq==seq else existing if existing and existing.seq==seq and existing.name==source.name.text() else Sequence(name=source.name.text() or "Fragment",seq=seq,topology="linear"))
                model=model if seq else None
                if hasattr(self.owner,'gibson'):model=self.owner.gibson.source_overlay(model)
                if self.fragment_map.sequence is not model:self.fragment_map.set_sequence(model)
                else:self.fragment_map.update()
                from core.cloning_regions import region_intervals
                try:self.fragment_map.set_selection_parts(region_intervals(len(seq),source.start.value(),source.end.value(),source._is_circular_source()))
                except ValueError:self.fragment_map.set_selection(None)
            except ValueError:self.fragment_map.set_sequence(None)
        for preview in self.previews:preview.sync_source()

    def _select_feature(self,feature,vector):
        if feature is None:return
        from core.cloning_regions import selection_arc
        model=self.vector_map.sequence if vector else self.fragment_map.sequence
        if model is None:return
        parts=feature.parts or ([(feature.start,len(model)),(0,feature.end)] if feature.start>feature.end and model.is_circular else [(feature.start,feature.end)])
        arc=selection_arc(parts,len(model),model.is_circular and not vector)
        if arc is None:
            self.status.setText('This feature spans separate regions or the circular origin. Select one contiguous region to set cloning coordinates.');return
        if vector:self._select_replacement(*arc)
        else:self._select_fragment(*arc)

    def _select_fragment(self,start,end):
        source=self.owner._insert
        if not source.start.isEnabled() or not source.end.isEnabled():return
        n=source.end.maximum()
        if not (0<=start<n and 0<end<=n and (start<end or source._is_circular_source())):return
        source.start.setValue(start+1);source.end.setValue(end)

    def _select_opening(self,position):
        vector=getattr(getattr(self.owner,'gibson',None),'vector_controls',None)
        if vector is not None and vector.restriction.isChecked():
            vector.select_cut_position(position);return
        self.owner._lin_mode.setCurrentIndex(0);self.owner._lin_pos.setValue(position+1)

    def _select_replacement(self,start,end):
        if not 0<=start<end<=self.owner._replace_end.maximum():return
        self.owner._lin_mode.setCurrentIndex(3)
        self.owner._replace_start.setValue(start+1);self.owner._replace_end.setValue(end)

    def preview(self):
        self.invalidate()
        source=getattr(getattr(self.owner,'core',None),'sequence',None)
        if hasattr(self.owner,'gibson'):
            source=self.owner.gibson.source() if self.owner.gibson.mode.currentIndex()!=2 else None
        elif hasattr(self.owner,'golden'):
            source=self.owner.golden.source() if self.owner.golden.active() else None
        if self.vector_map is not None and source is not None and source.file_metadata.get('strandedness')=='single':
            message='Use a double-stranded vector. Prepare double-stranded DNA before this cloning operation.'
            self.owner._result.setPlainText(message);self.status.setText(message);return
        previous=self.owner.blockSignals(True)
        try:
            self.owner._simulate()
            last=getattr(self.owner,"_last",None)
            if isinstance(last,tuple):product,report=last
            elif last is not None and last.success:
                product=last.to_sequence(circular=self.owner._circular.isChecked())
                report=last.report()
            else:
                self.status.setText(self.owner._result.toPlainText() or "No product. Review the fragment inputs.")
                return
            self._product,self._report=product,report
            if not product.chemistry:
                from core.chemistry import default_chemistry
                product.chemistry=default_chemistry()
                report+='\nProduct methylation/end preparation is unknown or mixed; it is not inferred from the assembled sequence. Record a new preparation before subsequent chemistry-dependent operations.'
                self._report=report
            product.comments=report
            if not self.name.text():self.name.setText(product.name)
            self.product_map.set_sequence(product)
            if hasattr(self.owner,'gibson') or getattr(self.owner,'_scarless_plan',None) is not None:self.product_map.set_color_mode('History Colors',True)
            if hasattr(self.owner,'gibson'):self.refresh_sources()
            if getattr(self.owner,'_scarless_plan',None) is not None:self.refresh_sources();self.owner._preview_fragment()
            for preview in self.previews:preview.sync_source()
            from core.assembly_junctions import read_junctions
            from core.workspace_state import reference_hash
            self._junction_review=read_junctions(product);self._preview_source=self._source_state();self._preview_source_inputs=self._source_state(ignore_primers=True);self._product_hash=reference_hash(product.seq)
            self._preview_primer_records=self._primer_annotation_state() if hasattr(self.owner,'_inserts') else None
            if self._junction_review:
                from core.assembly_junctions import junction_context
                product.comments=report+'\n\nAssembly boundary review\n'+'\n\n'.join(junction_context(product,i)['text'] for i in range(len(self._junction_review['junctions'])))
            rows=([(r['left'],r['right'],r['detail'],'before '+str(r['boundary']+1) if r['boundary']<len(product) else 'after '+str(len(product))) for r in self._junction_review['junctions']] if self._junction_review is not None else getattr(self.owner,"_junction_data",[]))
            if not rows and hasattr(last,"fragments"):
                rows=[(f.name,"5′ / 3′ ends",f"{f.overhang_5p} / {f.overhang_3p}") for f in last.fragments]
            self.junctions.blockSignals(True);self.junctions.setRowCount(len(rows))
            for i,row in enumerate(rows):
                for j,value in enumerate(row):
                    item=QTableWidgetItem(str(value));item.setToolTip(str(value));self.junctions.setItem(i,j,item)
            self.junctions.clearSelection();self.junctions.setCurrentCell(-1,-1);self.junctions.blockSignals(False)
            for button in (self.previous_junction,self.next_junction,self.copy_junction):button.setEnabled(self._junction_review is not None and bool(self._junction_review['junctions']))
            self.tabs.setCurrentIndex(self.tabs.count()-1)
            self.assemble_button.setEnabled(True)
            self.status.setText(f"Preview: {len(product):,} bp {product.topology}. Review junctions, primers and report before assembling.")
        except (ValueError,ZeroDivisionError) as exc:
            self.owner._result.setPlainText(str(exc));self.status.setText(str(exc))
        finally:self.owner.blockSignals(previous)

    def assemble(self):
        if not self._current_preview():return
        from copy import deepcopy
        product=deepcopy(self._product)
        product.name=self.name.text().strip() or product.name
        from core.experiment_history import link_product
        fragments=[]
        if hasattr(self.owner,'_inserts'):fragments=self.owner._inserts.fragments()
        elif hasattr(self.owner,'_table'):
            from core.sequence import clean_sequence
            fragments=[(self.owner._table.item(i,0).text(),clean_sequence(self.owner._table.item(i,1).text())) for i in range(self.owner._table.rowCount())]
        elif hasattr(self.owner,'_insert'):
            fragments=[(self.owner._insert.name.text() or 'Insert',self.owner._insert.sequence())]
        if hasattr(self.owner,'gibson'):self.owner.gibson.link_history(product)
        elif getattr(self.owner,'_scarless_plan',None) is not None:
            from cloning.golden_gate_scarless import link_history
            link_history(self.owner._scarless_plan,product)
        else:link_product(getattr(self.owner,'core',None),product,self._report.splitlines()[0],fragments,use_vector=not hasattr(self.owner,'_table'))
        self._opening_product=True
        try:self.owner.product_ready.emit(product,self._report)
        finally:self._opening_product=False


def arrange_workflow(owner,layout,vector,fragment,product,button):
    # Nested row layouts must be detached before being installed in their page.
    from PySide6.QtWidgets import QLayout
    for item in vector+fragment+product:
        if isinstance(item,QLayout):layout.removeItem(item);item.setParent(None)
    owner._workflow=CloningWorkflow(owner,layout,vector,fragment,product,button)
    # Some legacy methods wrapped the whole tool in a scrolling form. Only the
    # settings panes scroll now, keeping stage navigation and assembly visible.
    root=owner.layout()
    if root is not layout:
        layout.removeWidget(owner._workflow);owner._workflow.setParent(owner)
        while root.count():
            item=root.takeAt(0);widget=item.widget()
            if widget is not None:widget.hide()
        root.addWidget(owner._workflow)
