"""Linked Map/Sequence inspection shared by the cloning workspaces."""
from copy import deepcopy
import json
from PySide6.QtCore import Qt,Signal,QTimer
from PySide6.QtWidgets import QWidget,QVBoxLayout,QHBoxLayout,QTabWidget,QLabel,QPushButton,QTableWidget,QTableWidgetItem,QHeaderView,QLineEdit,QApplication,QTreeWidgetItem,QToolButton,QMenu
from PySide6.QtGui import QColor
from core.sequence import Sequence
from core.primers import Primer
from core.compatibility import content_fingerprint
from ui.map_widget import MapWidget
import ui.theme as theme


class CloningPreview(QWidget):
    detect_features_requested=Signal()
    def __init__(self,parent=None,coordinate_input=True,product=False,origin_input=False):
        super().__init__(parent);self.viewer=None;self._signature=None;self._syncing=False;self._position=0;self.coordinate_input=coordinate_input
        self.origin_input=origin_input
        self._reading_source=None;self._pending_reading_context=None;self._applied_selection=None
        self._record_refresh=QTimer(self);self._record_refresh.setSingleShot(True);self._record_refresh.timeout.connect(self.sync_source)
        layout=QVBoxLayout(self);layout.setContentsMargins(0,0,0,0);layout.setSpacing(0)
        self.views=QTabWidget();self.views.setProperty('role','previewViews');self.views.setDocumentMode(True);self.views.tabBar().setExpanding(False)
        self.map_widget=MapWidget();self.map=self.map_widget.canvas;self.map.setMinimumSize(240,200);self.views.addTab(self.map_widget,'Map')
        self.sequence_page=QWidget();self.sequence_layout=QVBoxLayout(self.sequence_page);self.sequence_layout.setContentsMargins(0,0,0,0);self.views.addTab(self.sequence_page,'Sequence');layout.addWidget(self.views,1)
        from ui.preview_record_tree import PreviewFeatureTree,PreviewPrimerTree
        feature_page=QWidget();feature_layout=QVBoxLayout(feature_page);feature_layout.setContentsMargins(0,4,0,0)
        feature_find=QHBoxLayout();self.feature_filter=QLineEdit();self.feature_filter.setPlaceholderText('Find Features');self.feature_filter.setClearButtonEnabled(True);self.feature_filter.setFixedWidth(180)
        self.feature_filter.setToolTip('Find by feature name, type or region')
        self.feature_count=QLabel('0 of 0');self.inspect_feature_button=QPushButton('Inspect Feature');self.inspect_feature_button.setEnabled(False)
        self.inspect_feature_button.setToolTip('Open the selected feature’s read-only details (Enter in the table).')
        feature_find.addWidget(self.feature_filter);feature_find.addStretch();feature_find.addWidget(self.feature_count);feature_find.addWidget(self.inspect_feature_button);feature_layout.addLayout(feature_find)
        self.features=PreviewFeatureTree(self);self.features.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        self.features.before_expand_all=self._can_expand_features
        for column in range(1,6):self.features.horizontalHeader().setSectionResizeMode(column,QHeaderView.ResizeToContents)
        self._feature_options=QToolButton();self._feature_options.setText('Options');self._feature_options.setPopupMode(QToolButton.InstantPopup)
        self._feature_options_menu=QMenu(self._feature_options);self._feature_options.setMenu(self._feature_options_menu)
        self._feature_options_menu.addAction('Expand All',self.features.expandAll);self._feature_options_menu.addAction('Collapse All',self.features.collapseAll);feature_find.addWidget(self._feature_options)
        self.features.details_requested.connect(self._show_feature_details)
        self.features.setEditTriggers(QTableWidget.NoEditTriggers);self.features.setSelectionBehavior(QTableWidget.SelectRows);self.features.setSelectionMode(QTableWidget.SingleSelection)
        feature_layout.addWidget(self.features,1);self.views.addTab(feature_page,'Features (0)');self.features.cellClicked.connect(self._feature_row);self.features.cellDoubleClicked.connect(self._inspect_feature_row)
        self.features.inspect_requested.connect(self._inspect_feature_row);self.features.row_navigated.connect(self._feature_row)
        self.features.itemSelectionChanged.connect(self._update_feature_inspect_button);self.feature_filter.textChanged.connect(self._filter_features)
        self.inspect_feature_button.clicked.connect(lambda:self._inspect_feature_row(self.features.selected_record_row()))
        self._feature_signature=None;self._feature_records=[]
        self._primer_signature=None;self._primer_records=[]
        self._selected_primer=None
        primer_page=QWidget();primer_layout=QVBoxLayout(primer_page);primer_layout.setContentsMargins(0,4,0,0)
        find_row=QHBoxLayout();self.primer_filter=QLineEdit();self.primer_filter.setPlaceholderText('Find Primers');self.primer_filter.setClearButtonEnabled(True);self.primer_filter.setFixedWidth(180)
        self.primer_filter.setToolTip('Find by primer name or complete ordered sequence')
        self.primer_count=QLabel('0 of 0');self.copy_primer_button=QPushButton('Copy Primer');self.copy_primer_button.setEnabled(False);self.copy_primer_button.setToolTip('Copy the selected ordered oligo, including its 5′ tail (Ctrl+C in the table).');self.copy_primer_button.clicked.connect(self._copy_primer_row)
        self.inspect_primer_button=QPushButton('Inspect Primer');self.inspect_primer_button.setEnabled(False)
        self.inspect_primer_button.setToolTip('Open the selected primer’s read-only details (Enter in the table).')
        find_row.addWidget(self.primer_filter);find_row.addStretch();find_row.addWidget(self.primer_count);find_row.addWidget(self.copy_primer_button);primer_layout.addLayout(find_row)
        find_row.addWidget(self.inspect_primer_button)
        self.primers=PreviewPrimerTree(self)
        self.primers.horizontalHeader().setMinimumSectionSize(48);self.primers.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents);self.primers.horizontalHeader().setSectionResizeMode(0,QHeaderView.Stretch)
        self.primers.horizontalHeader().setSectionResizeMode(1,QHeaderView.Interactive);self.primers.setColumnWidth(1,280)
        self._primer_options=QToolButton();self._primer_options.setText('Options');self._primer_options.setPopupMode(QToolButton.InstantPopup)
        self._primer_options_menu=QMenu(self._primer_options);self._primer_options.setMenu(self._primer_options_menu)
        self._primer_options_menu.addAction('Expand All',self.primers.expandAll);self._primer_options_menu.addAction('Collapse All',self.primers.collapseAll)
        self._ordered_column_action=self._primer_options_menu.addAction('Show Ordered Sequence Column');self._ordered_column_action.setCheckable(True)
        self._ordered_column_action.toggled.connect(lambda checked:self.primers.setColumnHidden(1,not checked));find_row.addWidget(self._primer_options)
        self.primers.setEditTriggers(QTableWidget.NoEditTriggers);self.primers.setSelectionBehavior(QTableWidget.SelectRows);self.primers.setSelectionMode(QTableWidget.SingleSelection)
        self.primers.setSortingEnabled(True);self.primers.sortItems(0,Qt.AscendingOrder);primer_layout.addWidget(self.primers,1)
        self.views.addTab(primer_page,'Primers (0)');self.primer_filter.textChanged.connect(self._filter_primers)
        self.primers.model().layoutChanged.connect(self._filter_primers)
        self.primers.cellClicked.connect(self._primer_row);self.primers.cellDoubleClicked.connect(self._inspect_primer_row)
        self.primers.inspect_requested.connect(self._inspect_primer_row);self.primers.row_navigated.connect(self._primer_row)
        self.inspect_primer_button.clicked.connect(lambda:self._inspect_primer_row(self.primers.selected_record_row()))
        self.primers.copy_requested.connect(self._copy_primer_row);self.primers.itemSelectionChanged.connect(self._update_primer_copy_button)
        self.detect_button=QPushButton('Detect Features…');self.detect_button.setVisible(False);self.detect_button.clicked.connect(self.detect_features_requested)
        self.views.setCornerWidget(self.detect_button,Qt.TopRightCorner)
        self._hint=('Read-only preview. Select a region to set cloning coordinates.' if coordinate_input else
                    'Read-only product preview. Select bases to inspect assembly junctions.' if product else
                    'Read-only source preview. Select bases to inspect this input sequence.')
        self.notice=QLabel(self._hint);self.notice.setTextFormat(Qt.PlainText);self.notice.setWordWrap(True);self.notice.setProperty('role','dim');layout.addWidget(self.notice)
        self.views.currentChanged.connect(self._view_changed);self.map.region_selected.connect(self._map_range);self.map.position_clicked.connect(self._map_position);self.map.feature_clicked.connect(self._map_feature);self.map.feature_double_clicked.connect(lambda feature:self.inspect_feature(feature,self.map.sequence))
        self.map.ranges_requested.connect(self.focus_ranges)
        self.map.selection_changed.connect(self._map_selection)
        theme.subscribe(self._refresh_record_palette)
    def _view_changed(self,index):
        if index==1 and self.viewer is None:
            from ui.sequence_viewer import SequenceViewer
            self.viewer=SequenceViewer();self.viewer._edit_btn.setEnabled(False);self.viewer._edit_btn.hide();self.viewer._translation_btn.hide();self.viewer._act_align.setEnabled(False)
            self.viewer._sidebar_menus['primers'].actions()[0].setEnabled(False)
            for action in self.viewer._sidebar_menus['colors'].actions():
                if action.text() in ('Set DNA Color…','Clear Selected DNA Colors'):action.setEnabled(False)
            self.viewer.canvas()._inspection_enabled=True
            self.viewer.feature_activated.connect(lambda feature:self.inspect_feature(feature,self.viewer.sequence))
            self.viewer.primer_activated.connect(lambda primer:self.inspect_primer(primer,self.viewer.sequence,self.viewer.canvas()._active_primer_site))
            self.viewer.sequence_ready.connect(self._sequence_ready);self.viewer.selection_changed.connect(self._sequence_range)
            self.sequence_layout.addWidget(self.viewer);self._signature=None
        self.sync_source()
        if index==1 and self.viewer is not None and self.viewer.canvas()._active_primer is not None:
            self.viewer.canvas().request_primer_reveal()
        if self.views.widget(index).isAncestorOf(self.features):self._filter_features()

    def showEvent(self,event):
        super().showEvent(event)
        if hasattr(self,'_feature_records') and self.views.currentWidget().isAncestorOf(self.features):self._filter_features()

    def sync_source(self):
        if self._syncing:return
        source=self.map.sequence;signature=self._record_signature(source)
        display_signature=None if source is None else (signature,json.dumps([source.dna_colors,source.history_colors,source.hybridization],sort_keys=True))
        self.detect_button.setEnabled(source is not None and len(source)>0)
        if signature!=self._primer_signature:
            from ui.preview_record_tree import PreviewPrimerItem
            from core.oligo_properties import oligo_properties
            from ui.primer_colors import primer_color
            expanded=self._expanded_record_ids(self.primers,self._primer_records);selected=self._selected_preview_record(self.primers,self._primer_records)
            if source is None or not any(p is self._selected_primer for p in source.primers):self._selected_primer=None
            self._primer_signature=signature;self._primer_records=list(source.primers) if source is not None else []
            self.primers.blockSignals(True);self.primers.setSortingEnabled(False);self.primers.clear()
            for row,p in enumerate(self._primer_records):
                properties=oligo_properties(p.sequence)
                values=(p.name,p.sequence,p.length,f'{p.start+1:,}–{p.end:,}' if p.is_bound else 'Not found','←' if p.strand<0 else '→','',f'{properties.tm:.1f}' if properties.tm is not None else '—')
                item=PreviewPrimerItem([str(value) for value in values]);item.setFlags(Qt.ItemIsEnabled|Qt.ItemIsSelectable);item.setData(0,Qt.UserRole,row)
                for col,value in enumerate(values):
                    item.setToolTip(col,str(value))
                    if not p.visible:item.setForeground(col,QColor(theme.c('text_dim')))
                item.setFont(0,theme.ui_font(9,True));item.setFont(1,theme.mono_font(9));item.setData(5,Qt.DecorationRole,QColor(primer_color(p)))
                item.setData(3,Qt.UserRole+1,p.start if p.is_bound else float('inf'));item.setData(5,Qt.UserRole+1,primer_color(p));item.setToolTip(5,primer_color(p))
                self.primers.addTopLevelItem(item)
                ordered='\n'.join(p.sequence[i:i+50] for i in range(0,min(len(p.sequence),300),50))
                if len(p.sequence)>300:ordered+='\n… Preview of first 300 bases; Copy Primer retains the complete oligo.'
                details=f'Ordered primer (5′→3′)\n{ordered}\n{p.length:,} nt · Full oligo Tm: {values[6]}'+(' °C' if properties.tm is not None else ' (unavailable)')
                details+=f" · GC: {properties.gc:.1f}%" if properties.gc is not None else ' · GC unavailable'
                if properties.reason:details+='\n'+properties.reason
                if p.description:details+='\n'+p.description[:300]
                details+='\nRead-only annotation review. Inspect Primer opens full binding details.'
                self.primers.add_details(row,details,theme.mono_font(9));item.setExpanded(id(p) in expanded)
                if p is selected:item.setSelected(True);self.primers.setCurrentItem(item)
            self.primers.setSortingEnabled(True);self.primers.blockSignals(False);self._filter_primers();self.views.setTabText(next(i for i in range(self.views.count()) if self.views.widget(i).isAncestorOf(self.primers)),f'Primers ({len(self._primer_records)})')
        if signature!=self._feature_signature:
            from core.feature_summary import feature_regions
            expanded=self._expanded_record_ids(self.features,self._feature_records);selected=self._selected_preview_record(self.features,self._feature_records)
            self._feature_signature=signature;self._feature_records=list(source.features) if source is not None else []
            self.features.blockSignals(True);self.features.clear()
            for row,f in enumerate(self._feature_records):
                try:
                    regions=feature_regions(source,f);region=', '.join(f'{a+1:,}–{b:,}' for a,b in regions);size=f'{sum(b-a for a,b in regions):,} bp'
                except (ValueError,TypeError):region='Review location';size='—'
                label=f.label
                if isinstance(label,(list,tuple)):label=label[0] if label else f.type
                item=QTreeWidgetItem([str(label or f.type),region,size,'','←' if f.strand<0 else '→',f.type]);item.setFlags(Qt.ItemIsEnabled|Qt.ItemIsSelectable);item.setData(0,Qt.UserRole,row)
                item.setFont(0,theme.ui_font(9,True));item.setData(3,Qt.DecorationRole,QColor(f.color or '#888888'))
                for col in range(6):
                    item.setToolTip(col,item.text(col))
                    if not f.visible:item.setForeground(col,QColor(theme.c('text_dim')))
                self.features.addTopLevelItem(item);self.features.add_detail_placeholder(row);item.setExpanded(id(f) in expanded)
                if f is selected:item.setSelected(True);self.features.setCurrentItem(item)
            self.features.blockSignals(False)
            self._filter_features();self.views.setTabText(next(i for i in range(self.views.count()) if self.views.widget(i).isAncestorOf(self.features)),f'Features ({len(self._feature_records)})')
        if self.viewer is None:return
        if display_signature!=self._signature or self.viewer.sequence is None and source is not None:
            from ui.preview_reading_context import capture,origin,dna_key
            canvas=self.viewer.canvas();parts=self._map_parts()
            same_input=(source is not None and self._reading_source is not None and origin(source) is origin(self._reading_source))
            context=capture(canvas,source) if same_input and sorted(canvas.selected_ranges())==sorted(parts) else None
            self._signature=display_signature
            # Copy display data only. Imported source archives and editing engines
            # are deliberately not attached to this inspection widget.
            model=None if source is None else Sequence(name=source.name,seq=source.seq,topology=source.topology,
                features=[f.copy() for f in source.features],primers=[Primer.from_dict(p.to_dict()) for p in source.primers],
                dna_colors=deepcopy(source.dna_colors),history_colors=deepcopy(source.history_colors),hybridization=deepcopy(source.hybridization))
            if model is not None and source.file_metadata.get('strandedness') in ('single','double'):model.file_metadata['strandedness']=source.file_metadata['strandedness']
            self._reading_source=source;self._pending_reading_context=(model,context) if context is not None else None
            self._syncing=True
            try:self.viewer.set_sequence(model)
            finally:self._syncing=False
        self.viewer.set_enzyme_sites(self.map._enzyme_sites)
        if self._selection_key()!=self._applied_selection:self._sequence_ready(self.viewer.sequence)

    @staticmethod
    def _record_signature(source):
        return None if source is None else (content_fingerprint(source),id(source),tuple(id(f) for f in source.features),tuple(id(p) for p in source.primers))

    @staticmethod
    def _tree_record(tree,records,row):
        item=tree.topLevelItem(row) if 0<=row<tree.rowCount() else None
        index=item.data(0,Qt.UserRole) if item is not None else None
        return records[index] if isinstance(index,int) and 0<=index<len(records) else None

    def _expanded_record_ids(self,tree,records):
        return {id(record) for row in range(tree.rowCount()) if tree.topLevelItem(row).isExpanded() and (record:=self._tree_record(tree,records,row)) is not None}

    def _selected_preview_record(self,tree,records):
        return self._tree_record(tree,records,tree.selected_record_row())

    def _show_feature_details(self,row):
        if not self.features._review_expanding_all and not self._can_expand_features():return
        feature=self._tree_record(self.features,self._feature_records,row)
        if feature is None:return
        from ui.feature_details import card_text
        _,body=card_text(self.map.sequence,feature,theme.mono_family(),theme.c('text_dim'))
        self.features.show_details(row,body)

    def _can_expand_features(self):
        # A synchronous Expand All validates the source once, before rendering.
        if self.map.sequence is None or self._record_signature(self.map.sequence)!=self._feature_signature:
            self.notice.setText('Source changed. Refreshing feature details.');self._record_refresh.start(0);return False
        return True

    def _refresh_record_palette(self):
        from ui.primer_colors import primer_color
        for tree,records in ((self.features,self._feature_records),(self.primers,self._primer_records)):
            tree.blockSignals(True)
            try:
                for row in range(tree.rowCount()):
                    record=self._tree_record(tree,records,row)
                    if record is None:continue
                    item=tree.topLevelItem(row)
                    for column in range(tree.columnCount()):item.setForeground(column,QColor(theme.c('text') if record.visible else theme.c('text_dim')))
                    if tree is self.primers:
                        item.setData(5,Qt.DecorationRole,QColor(primer_color(record)));item.setData(5,Qt.UserRole+1,primer_color(record));item.setToolTip(5,primer_color(record))
            finally:tree.blockSignals(False)
        self._render_expanded_features([row for row in range(self.features.rowCount()) if self.features.topLevelItem(row).isExpanded()])

    def _render_expanded_features(self,rows):
        if not rows or not self._can_expand_features():return
        previous=self.features._review_expanding_all;self.features._review_expanding_all=True
        try:
            for row in rows:self._show_feature_details(row)
        finally:self.features._review_expanding_all=previous
    def inspect_feature(self,feature,source):
        from ui.annotation_inspector import AnnotationInspector
        try:dialog=AnnotationInspector.for_feature(source,feature,self)
        except ValueError as error:self.notice.setText(str(error));return
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _filter_features(self,*_):
        terms=self.feature_filter.text().casefold().split();visible=0;expanded=[]
        for row in range(self.features.rowCount()):
            text=' '.join(self.features.item(row,c).text() for c in range(6)).casefold()
            hidden=not all(term in text for term in terms);self.features.setRowHidden(row,hidden);visible+=not hidden
            if not hidden and self.features.topLevelItem(row).isExpanded():expanded.append(row)
        self._render_expanded_features(expanded)
        self.feature_count.setText(f'{visible:,} of {len(self._feature_records):,}')
        row=self.features.currentRow()
        if row>=0 and self.features.isRowHidden(row):self.features.clearSelection();self.features.setCurrentCell(-1,-1)
        self._update_feature_inspect_button()

    def _update_feature_inspect_button(self):
        self.inspect_feature_button.setEnabled(self.features.selected_record_row()>=0)

    def _feature_record(self,row):
        if self.map.sequence is None or self._record_signature(self.map.sequence)!=self._feature_signature:
            self.sync_source();self.features.clearSelection();self.features.setCurrentCell(-1,-1);self._update_feature_inspect_button()
            self.notice.setText('Source changed. Select a feature again to inspect its current annotation.');return None
        if not 0<=row<len(self._feature_records) or self.features.isRowHidden(row):return None
        return self._tree_record(self.features,self._feature_records,row)

    def _inspect_feature_row(self,row,column=0):
        feature=self._feature_record(row)
        if feature is not None:self.inspect_feature(feature,self.map.sequence)

    def _filter_primers(self,*_):
        terms=self.primer_filter.text().casefold().split();visible=0
        for row in range(self.primers.rowCount()):
            text=' '.join(self.primers.item(row,c).text() for c in (0,1)).casefold()
            hidden=not all(term in text for term in terms);self.primers.setRowHidden(row,hidden);visible+=not hidden
        self.primer_count.setText(f'{visible:,} of {len(self._primer_records):,}')
        row=self.primers.currentRow()
        if row>=0 and self.primers.isRowHidden(row):self.primers.clearSelection();self.primers.setCurrentCell(-1,-1)
        self._update_primer_copy_button()

    def _update_primer_copy_button(self):
        row=self.primers.selected_record_row()
        item=self.primers.item(row,1) if row>=0 else None
        self.copy_primer_button.setEnabled(item is not None and bool(item.text()) and not self.primers.isRowHidden(row))
        self.inspect_primer_button.setEnabled(row>=0 and not self.primers.isRowHidden(row))

    def _copy_primer_row(self):
        row=self.primers.selected_record_row()
        if row<0:return
        primer=self._primer_record(row)
        if primer is None:
            self.primers.clearSelection();self.primers.setCurrentCell(-1,-1);self._update_primer_copy_button();return
        if not primer.sequence:return
        QApplication.clipboard().setText(primer.sequence)
        self.notice.setText(f'Copied {primer.name} · {primer.length:,} nt · ordered 5′→3′ sequence.')

    def _primer_record(self,row):
        if self.map.sequence is None or self._record_signature(self.map.sequence)!=self._primer_signature:
            self.sync_source();self.primers.clearSelection();self.primers.setCurrentCell(-1,-1);self._update_primer_copy_button()
            self.notice.setText('Source changed. Select a primer again to inspect its current annotation.');return None
        if not 0<=row<self.primers.rowCount() or self.primers.isRowHidden(row):return None
        item=self.primers.item(row,0);index=item.data(Qt.UserRole) if item is not None else None
        return self._primer_records[index] if isinstance(index,int) and 0<=index<len(self._primer_records) else None

    def _primer_row(self,row,column=0):
        primer=self._primer_record(row)
        if primer is None or not primer.is_bound:return
        n=len(self.map.sequence);a,b=primer.start,primer.end
        if not 0<=a<n or not a<b<=a+n or (not self.map.sequence.is_circular and b>n):return
        ranges=[(a,min(b,n))]+([(0,b-n)] if b>n else [])
        self.map.select_feature(None)
        self.map.set_selection_parts(ranges)
        self._selected_primer=primer
        if self.viewer is not None:self.sync_source()

    def _inspect_primer_row(self,row,column=0):
        primer=self._primer_record(row)
        if primer is not None:self.inspect_primer(primer,self.map.sequence)

    def inspect_primer(self,primer,source,site=None):
        from ui.annotation_inspector import AnnotationInspector
        try:dialog=AnnotationInspector.for_primer(source,primer,site,self)
        except ValueError as error:self.notice.setText(str(error));return
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _feature_row(self,row,column=0):
        feature=self._feature_record(row)
        if feature is None:return
        self.map.select_feature(feature);self.map.feature_clicked.emit(feature)

    def set_enzyme_sites(self,sites):
        self.map.set_enzyme_sites(sites)
        if self.viewer is not None:self.viewer.set_enzyme_sites(sites)

    def _map_parts(self):
        return [(a,b) for a,b in (self.map._selection_parts or ([self.map._selection] if self.map._selection else [])) if b>a]

    def _selection_key(self):
        return (tuple(self._map_parts()),id(self._selected_primer) if self._selected_primer is not None else None,self._position)

    def _sequence_ready(self,sequence):
        if self.viewer is None or self.viewer.canvas().sequence is not sequence:return
        previous=self._syncing
        try:
            self._apply_map_selection(sequence)
            pending=self._pending_reading_context
            if pending is not None and pending[0] is sequence:
                from ui.preview_reading_context import restore
                self._syncing=True;restore(self.viewer.canvas(),self.map.sequence,pending[1]);self._pending_reading_context=None
            self._applied_selection=self._selection_key()
        finally:self._syncing=previous

    def _apply_map_selection(self,sequence):
        if self.viewer is None or self.viewer.canvas().sequence is not sequence:return
        parts=self.map._selection_parts or ([self.map._selection] if self.map._selection else [])
        if self._selected_primer is not None and sequence is not None:
            p=self._selected_primer;n=len(sequence)
            expected=[(p.start,min(p.end,n))]+([(0,p.end-n)] if p.end>n else [])
            if sorted(parts)!=sorted(expected):self._selected_primer=None
        if self._selected_primer is not None and sequence is not None:
            index=next((i for i,p in enumerate(self._primer_records) if p is self._selected_primer),None)
            if index is not None and index<len(sequence.primers):
                self._syncing=True
                try:
                    self.viewer.canvas()._select_primer(sequence.primers[index])
                    if parts:self.viewer.canvas()._select_parts(parts)
                finally:self._syncing=False
                return
        canvas=self.viewer.canvas()
        if canvas._active_primer is not None and canvas.selected_ranges()==parts:
            canvas.request_primer_reveal();return
        if canvas._active_primer is not None:canvas._clear_annotation_selection()
        if parts:
            self._syncing=True
            try:
                self.viewer.canvas()._select_parts(parts);self.viewer.canvas().scroll_to(parts[0][0])
            finally:self._syncing=False
        elif sequence is not None:
            self._syncing=True
            try:self.viewer.canvas().select_range(min(self._position,len(sequence)),min(self._position,len(sequence)))
            finally:self._syncing=False
    def _map_range(self,start,end):
        self._selected_primer=None
        self._position=start;self.map.set_selection(start,end)
        if self.viewer is None or self._syncing:return
        self.sync_source();self._syncing=True
        try:
            from core.cloning_regions import region_intervals
            sequence=self.map.sequence
            if sequence is not None and start>end and sequence.is_circular:
                parts=region_intervals(len(sequence),start+1,end,True);self.map.set_selection_parts(parts);self.viewer.canvas()._select_parts(parts)
            else:self.viewer.canvas().select_range(start,end)
        finally:self._syncing=False

    def _map_selection(self,parts):
        self._selected_primer=None
        if parts:self._position=parts[0][0]
        if self.viewer is None:return
        self._syncing=True
        try:
            canvas=self.viewer.canvas();canvas._clear_annotation_selection();canvas._select_parts(parts)
            if parts:canvas.scroll_to(parts[0][0])
            self._applied_selection=self._selection_key()
        finally:self._syncing=False
    def focus_ranges(self,ranges):
        self._selected_primer=None
        if self.viewer is not None:self.viewer.canvas()._clear_annotation_selection()
        self.map.set_selection_parts(ranges);self.views.setCurrentIndex(1);self.sync_source()
    def _map_position(self,position):self._map_range(position,position)
    def _map_feature(self,feature):
        if feature is None:return
        row=next((row for row in range(self.features.rowCount()) if self._tree_record(self.features,self._feature_records,row) is feature),None)
        if row is not None:
            if self.features.isRowHidden(row):self.feature_filter.clear()
            self.features.selectRow(row)
        self._selected_primer=None
        if self.viewer is not None:self.viewer.canvas()._clear_annotation_selection()
        parts=feature.parts or [[feature.start,feature.end]]
        if not feature.parts and feature.start>feature.end and self.map.sequence.is_circular:parts=[[feature.start,len(self.map.sequence)],[0,feature.end]]
        parts=[(a,b) for a,b in parts]
        self.map.set_selection_parts(parts)
        if self.viewer is None:return
        self.sync_source()
        self._syncing=True
        try:self.viewer.canvas()._select_parts(parts)
        finally:self._syncing=False
    def _sequence_range(self,start,end):
        if self._syncing or self.viewer is None:return
        self._selected_primer=None
        self._syncing=True
        try:
            parts=self.viewer.get_selected_ranges()
            if len(parts)>1:
                from core.cloning_regions import selection_arc
                sequence=self.map.sequence
                arc=selection_arc(parts,len(sequence),sequence.is_circular and self.origin_input) if sequence is not None else None
                self.map.set_selection_parts(parts)
                if arc is not None and self.coordinate_input:
                    self.notice.setText(self._hint);self._position=arc[0];self.map.region_selected.emit(*arc)
                else:self.notice.setText('Select one contiguous DNA region to define cloning coordinates.' if self.coordinate_input else 'Read-only preview. Selected annotation contains separate regions.')
                return
            self.notice.setText(self._hint)
            self._position=start;self.map._selected_feature=None
            self.map.set_selection(start,end)
            if start<end:self.map.region_selected.emit(start,end)
            else:self.map.position_clicked.emit(start)
        finally:
            self._applied_selection=self._selection_key();self._syncing=False
