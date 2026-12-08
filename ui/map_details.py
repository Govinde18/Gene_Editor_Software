"""A searchable, read-only overview of the annotations selected for a map."""
from dataclasses import dataclass
from PySide6.QtCore import Qt,QAbstractTableModel,QSortFilterProxyModel,Signal
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QLineEdit,QComboBox,QTableView,QHeaderView,QPushButton
from ui.sequence_selection import feature_ranges


@dataclass(frozen=True)
class MapDetail:
    kind:str
    name:str
    ranges:tuple
    strand:str=''
    cut:int|None=None

    @property
    def location(self):
        if self.cut is not None:return f'Cut boundary {self.cut+1:,}'
        return ', '.join(f'{a+1:,}–{b:,}' for a,b in self.ranges)


def map_records(canvas):
    sequence=canvas.sequence
    if sequence is None:return []
    n=len(sequence);rows=[]
    if canvas._show_features:
        for feature in sequence.features:
            parts=tuple(feature_ranges(feature,n))
            if feature.visible and parts:rows.append(MapDetail('Feature',str(feature.label),parts,'Forward' if feature.strand>0 else 'Reverse' if feature.strand<0 else 'None'))
    if canvas._show_primers:
        for primer in sequence.primers:
            if primer.visible and primer.is_bound:
                a,b=primer.start,primer.end
                parts=tuple((x,y) for x,y in ([(a,n),(0,b-n if b>n else b)] if b>n or a>b else [(a,b)]) if 0<=x<y<=n)
                if parts:rows.append(MapDetail('Primer',str(primer.name),parts,'Forward' if primer.strand>0 else 'Reverse'))
    if canvas._show_enzymes:
        groups={}
        for site in canvas._enzyme_sites:
            if 0<=site.cut_top<=n:groups.setdefault(site.cut_top,set()).add(site.enzyme)
        rows.extend(MapDetail('Enzyme',', '.join(sorted(names)),(),cut=position) for position,names in sorted(groups.items()))
    return sorted(rows,key=lambda row:(row.cut if row.cut is not None else min(a for a,b in row.ranges),row.kind,row.name.casefold()))


class MapDetailModel(QAbstractTableModel):
    HEADERS=('Type','Name','Location','Strand')
    def __init__(self,records,parent=None):super().__init__(parent);self.records=tuple(records)
    def rowCount(self,parent=None):return 0 if parent is not None and parent.isValid() else len(self.records)
    def columnCount(self,parent=None):return 0 if parent is not None and parent.isValid() else 4
    def data(self,index,role=Qt.DisplayRole):
        if not index.isValid() or not 0<=index.row()<len(self.records):return None
        row=self.records[index.row()]
        if role in (Qt.DisplayRole,Qt.ToolTipRole):return (row.kind,row.name,row.location,row.strand)[index.column()]
        if role==Qt.UserRole:
            if index.column()==2:return row.cut if row.cut is not None else min(a for a,b in row.ranges)
            return (row.kind,row.name,row.location,row.strand)[index.column()].casefold()
    def headerData(self,section,orientation,role=Qt.DisplayRole):
        if orientation==Qt.Horizontal and role==Qt.DisplayRole and 0<=section<4:return self.HEADERS[section]


class MapDetailFilter(QSortFilterProxyModel):
    kind='All';words=()
    def filterAcceptsRow(self,row,parent):
        item=self.sourceModel().records[row]
        return (self.kind=='All' or item.kind==self.kind) and all(word in ' '.join((item.kind,item.name,item.location,item.strand)).casefold() for word in self.words)


class MapDetailsDialog(QDialog):
    navigate=Signal(object)
    def __init__(self,records,source_name,length,can_navigate,parent=None):
        super().__init__(parent);self.can_navigate=can_navigate;self.setWindowTitle('Map Details');self.resize(860,560)
        layout=QVBoxLayout(self)
        title=QLabel(f'{source_name} · {length:,} bp');title.setTextFormat(Qt.PlainText);title.setWordWrap(True);layout.addWidget(title)
        explanation=QLabel('All annotations enabled for this map, including labels that do not fit. Filter the list and select an entry to navigate.');explanation.setWordWrap(True);layout.addWidget(explanation)
        bar=QHBoxLayout();self.search=QLineEdit();self.search.setPlaceholderText('Filter names, types or coordinates…');self.search.setClearButtonEnabled(True)
        self.kind=QComboBox();self.kind.addItems(['All','Feature','Primer','Enzyme']);bar.addWidget(self.search,1);bar.addWidget(self.kind);layout.addLayout(bar)
        self.model=MapDetailModel(records,self);self.proxy=MapDetailFilter(self);self.proxy.setSourceModel(self.model);self.proxy.setSortRole(Qt.UserRole)
        self.table=QTableView();self.table.setModel(self.proxy);self.table.setSelectionBehavior(QTableView.SelectRows);self.table.setSelectionMode(QTableView.SingleSelection);self.table.setEditTriggers(QTableView.NoEditTriggers)
        self.table.setAlternatingRowColors(True);self.table.setSortingEnabled(True);self.table.sortByColumn(-1,Qt.AscendingOrder)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive);self.table.horizontalHeader().setStretchLastSection(True)
        self.table.setColumnWidth(0,85);self.table.setColumnWidth(1,280);self.table.setColumnWidth(2,250);layout.addWidget(self.table,1)
        self.status=QLabel();self.status.setWordWrap(True);layout.addWidget(self.status)
        buttons=QHBoxLayout();buttons.addStretch();self.go=QPushButton('Go to Annotation');close=QPushButton('Close');buttons.addWidget(self.go);buttons.addWidget(close);layout.addLayout(buttons)
        self.search.textChanged.connect(self._filter);self.kind.currentTextChanged.connect(self._filter)
        self.table.selectionModel().selectionChanged.connect(self._state);self.table.doubleClicked.connect(self._navigate)
        self.go.clicked.connect(self._navigate);close.clicked.connect(self.reject);self._filter()

    def _filter(self,*_):
        self.proxy.kind=self.kind.currentText();self.proxy.words=tuple(self.search.text().casefold().split());self.proxy.invalidateFilter();self._state()

    def _state(self,*_):
        current=self.can_navigate();self.go.setEnabled(current and self.table.currentIndex().isValid())
        self.status.setText(f'{self.proxy.rowCount():,} of {len(self.model.records):,} entries' if current else 'The source has changed. Close this list and reopen Map Details to navigate the current annotations.')

    def _navigate(self,*_):
        self._state()
        index=self.proxy.mapToSource(self.table.currentIndex())
        if self.go.isEnabled() and index.isValid():
            self.navigate.emit(self.model.records[index.row()]);self.accept()
