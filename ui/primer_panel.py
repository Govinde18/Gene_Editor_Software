"""Primers panel: My Primers (checkboxes, map toggles), Design, Analyze."""

from __future__ import annotations
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QGroupBox, QTabWidget,
    QLineEdit, QSpinBox, QDoubleSpinBox, QPushButton, QTableWidget,
    QTableWidgetItem, QLabel, QTextEdit, QScrollArea, QHeaderView,
    QAbstractItemView, QDialog, QDialogButtonBox, QToolButton, QMessageBox,
    QApplication, QMenu, QColorDialog,
)
from PySide6.QtCore import Qt, Signal, QTimer
from PySide6.QtGui import QColor
from html import escape

import ui.theme as theme
from core.primers import Primer as CorePrimer, reverse_complement
from core.oligo_properties import oligo_properties
from ui.primer_colors import primer_color
from primer_design.engine import PrimerDesignEngine, Primer, PrimerPair
from primer_design.secondary_structure import full_analysis


def _primer_fwd_color():
    return theme.c("primer_fwd")


def _primer_rev_color():
    return theme.c("primer_rev")


def _tm_color(tm: float) -> str:
    if 55 <= tm <= 68:
        return theme.c("success")
    if 50 <= tm < 55 or 68 < tm <= 72:
        return theme.c("warning")
    return theme.c("danger")


def _gc_color(gc: float) -> str:
    if 40 <= gc <= 60:
        return theme.c("success")
    if 35 <= gc < 40 or 60 < gc <= 65:
        return theme.c("warning")
    return theme.c("danger")


class PrimerEditDialog(QDialog):
    def __init__(self, primer: CorePrimer | None = None, parent=None,sequence=None,site=None):
        super().__init__(parent)
        self.setWindowTitle("Edit Primer" if primer else "Add Primer")
        self.setMinimumWidth(420)
        lay = QVBoxLayout(self)
        form = QFormLayout()
        self._name = QLineEdit(primer.name if primer else "")
        self._seq = QLineEdit(primer.sequence if primer else "")
        self._seq.setFont(theme.mono_font(10))
        self._seq.setPlaceholderText("5' → 3' sequence (A/C/G/T, IUPAC ok)")
        self._desc = QLineEdit(primer.description if primer else "")
        form.addRow("Name:", self._name)
        form.addRow("Sequence:", self._seq)
        form.addRow("Description:", self._desc)
        lay.addLayout(form)
        self._stats = QLabel()
        self._stats.setWordWrap(True)
        lay.addWidget(self._stats)
        self._hint = QLabel("Matching 3′ regions can bind even with an unmatched 5′ extension. New or changed sequences use the site shown below; browsing sites for an unchanged saved primer keeps its primary site.")
        self._hint.setProperty("role", "dim")
        self._hint.setWordWrap(True)
        lay.addWidget(self._hint)
        self._binding_review=None;self._binding_button=None
        self.binding_preview = None
        if sequence is not None:
            from ui.primer_binding_preview import PrimerBindingPreview
            self.binding_preview = PrimerBindingPreview(sequence, primer, site, self)
            lay.addWidget(self.binding_preview)
            self.setMinimumWidth(680)
        if primer is not None and sequence is not None:
            from core.primer_binding_review import binding_review
            try:self._binding_review=binding_review(sequence,primer,site)
            except ValueError:pass
            if self._binding_review is not None:
                self._binding_button=QPushButton('Review Saved Primer Binding Sites…')
                self._binding_button.setToolTip('Read-only snapshot of the saved primer under the document’s current hybridization criteria. Changes in this editor are not applied to this review.')
                self._binding_button.clicked.connect(self._inspect_binding);lay.addWidget(self._binding_button)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self._ok = bb.button(QDialogButtonBox.Ok)
        self._seq.textChanged.connect(self._validate_sequence)
        self._validate_sequence()

    def _validate_sequence(self):
        sequence="".join(self._seq.text().upper().split())
        if self.binding_preview is not None and sequence != self.binding_preview.oligo:
            self.binding_preview.schedule(sequence)
        if self._binding_button is not None:
            self._binding_button.setEnabled(sequence==self._binding_review.oligo.upper())
        invalid=sorted(set(sequence)-set("ACGTNRYSWKMBDHV"))
        valid=not invalid and 8<=len(sequence)<=500
        self._ok.setEnabled(valid)
        if invalid:
            self._stats.setText("Unsupported characters: "+", ".join(invalid)+". Use DNA or IUPAC base codes.")
        elif not valid:
            self._stats.setText(f"{len(sequence)} nt · Enter a primer of 8–500 nucleotides.")
        else:
            primer=CorePrimer(sequence=sequence)
            tm=primer.compute_tm()
            melting=f"Tm {tm:.1f} °C" if set(sequence)<=set("ACGT") else "Tm unavailable for ambiguous bases"
            self._stats.setText(f"{len(sequence)} nt · GC {primer.gc:.1f}% · {melting}")
        return valid

    def _inspect_binding(self):
        if self._binding_review is None or self._binding_button is None or not self._binding_button.isEnabled():return
        from ui.annotation_inspector import AnnotationInspector
        dialog=AnnotationInspector.from_binding_review(self._binding_review,self)
        try:dialog.exec()
        finally:dialog.deleteLater()

    def accept(self):
        if self.binding_preview is not None and not self.binding_preview.source_current():
            self._hint.setText('Template changed. Close and reopen this editor before saving.')
            return
        if self._validate_sequence():super().accept()

    def selected_binding_site(self):
        return self.binding_preview.selected_site() if self.binding_preview is not None else None

    def values(self):
        from core.sequence import clean_sequence
        return (self._name.text().strip() or "Primer",
                clean_sequence(self._seq.text()),
                self._desc.text().strip())


# ====================================================================== #
class _MyPrimersTab(QWidget):
    primer_activated = Signal(int, int)        # start, end
    pcr_requested = Signal(object, object)     # fwd primer, rev primer (CorePrimer | None)

    def __init__(self, core, parent=None):
        super().__init__(parent)
        self.core = core
        self._rows: list[CorePrimer] = []
        self._sort_column=None;self._sort_reverse=False
        self._changing_visibility=False
        self._visibility_refresh=QTimer(self);self._visibility_refresh.setSingleShot(True);self._visibility_refresh.timeout.connect(self.refresh)
        self._seq_viewer = None
        self._build_ui()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        tb=QHBoxLayout()
        self._filter=QLineEdit();self._filter.setPlaceholderText('Find Primers');self._filter.setClearButtonEnabled(True)
        self._filter.setFixedWidth(180)
        self._filter.setToolTip('Find by primer name or ordered sequence. Filtering preserves visibility and PCR choices.')
        self._filter.textChanged.connect(self._filter_rows);tb.addWidget(self._filter)
        self._actions_button=QToolButton();self._actions_button.setText('Actions');self._actions_button.setPopupMode(QToolButton.InstantPopup)
        self._actions_menu=actions=QMenu(self._actions_button);self._actions_button.setMenu(actions);tb.addWidget(self._actions_button)
        actions.addAction('Add Primer…',self._add)
        self._edit_action=actions.addAction('Edit Highlighted Primer…',self._edit)
        self._delete_action=actions.addAction('Delete Highlighted Primer',self._delete)
        actions.addAction('Create Primer from Selection…',self._from_selection)
        actions.addAction('Import primer_bind Features…',self._import_features)
        actions.addSeparator()
        self._copy_action=actions.addAction('Copy Highlighted Primer',self._copy_selected)
        actions.addSeparator()
        actions.addAction('Show Selected Primers',lambda:self._apply_visibility(True))
        actions.addAction('Hide Selected Primers',lambda:self._apply_visibility(False))
        actions.addAction('Show All Primers',lambda:self._set_all(True))
        actions.addAction('Hide All Primers',lambda:self._set_all(False))
        actions.addSeparator()
        self._color_action=actions.addAction('Set Selected Primer Color…',self._choose_color)
        self._reset_color_action=actions.addAction('Use Strand Colors',lambda:self._apply_color(None))
        actions.addSeparator()
        actions.addAction('Select All Matching Primers',lambda:self._set_matching_checks(True))
        actions.addAction('Clear All Primer Checks',lambda:self._set_matching_checks(False))
        tb.addStretch();self._count=QLabel();tb.addWidget(self._count)
        self._details_button=QPushButton('Details…');self._details_button.setEnabled(False);self._details_button.clicked.connect(self._inspect_selected);tb.addWidget(self._details_button)
        self._btn_pcr=QPushButton('PCR…');self._btn_pcr.setProperty('primary','true')
        self._btn_pcr.setToolTip('Simulate PCR with the checked forward and reverse primers');self._btn_pcr.clicked.connect(self._pcr);tb.addWidget(self._btn_pcr)
        self._options_button=QToolButton();self._options_button.setText('Options');self._options_button.setPopupMode(QToolButton.InstantPopup)
        self._options_menu=options=QMenu(self._options_button);self._options_button.setMenu(options);tb.addWidget(self._options_button)
        options.addAction('Expand All',lambda:self._table.expandAll());options.addAction('Collapse All',lambda:self._table.collapseAll())
        self._sort_menu=sorting=options.addMenu('Sort By')
        for column,title in ((1,'Primer Name'),(3,'Length'),(9,'Color'),(4,'Full Oligo Tm'),(6,'Primary Binding Site'),(7,'Direction')):
            sorting.addAction(title,lambda checked=False,c=column:self._sort_by(c))
        self._columns_menu=menu=options.addMenu('Columns');layout.addLayout(tb)
        self._submenu_actions=[sorting.menuAction(),menu.menuAction()]

        from ui.primer_record_tree import PrimerRecordTree
        self._table = PrimerRecordTree(10);self._table.visibility_column=8
        self._table.setHorizontalHeaderLabels(["", "Primer", "Sequence (5'→3')", "Length", "Full oligo Tm", "GC%", "Binding site", "Direction", "", "Color"])
        self._table.setToolTip('Checkboxes select PCR/action records. The final eye shows or hides a primer independently. Space/Enter in the eye column also toggle visibility.')
        hh = self._table.horizontalHeader()
        hh.setStretchLastSection(False);hh.setMinimumSectionSize(32)
        hh.setSectionsClickable(True);hh.sectionClicked.connect(self._sort_by)
        hh.setSectionResizeMode(0, QHeaderView.Fixed)
        hh.setSectionResizeMode(1, QHeaderView.Stretch)
        self._table.setColumnWidth(1,150)
        hh.setSectionResizeMode(2, QHeaderView.Interactive)
        self._table.setColumnWidth(2,250)
        for c in (3, 4, 5, 6, 7,9):
            hh.setSectionResizeMode(c, QHeaderView.ResizeToContents)
        self._table.setColumnWidth(0,38);hh.setSectionResizeMode(8,QHeaderView.Fixed);self._table.setColumnWidth(8,34)
        for visual,logical in enumerate((0,1,3,9,6,7,4,2,5,8)):hh.moveSection(hh.visualIndex(logical),visual)
        self._table.headerItem().setToolTip(0,'Select primers for PCR and Actions')
        self._table.headerItem().setToolTip(8,'Primer visibility on map and sequence')
        self._table.headerItem().setToolTip(4,'Full ordered oligo, including extensions. Nearest-neighbor estimate using the application reaction defaults; not primer–template binding Tm.')
        for column,title in [(2,'Ordered Sequence'),(3,'Length'),(9,'Color'),(4,'Full Oligo Tm'),(5,'GC Content'),(6,'Primary Binding Site'),(7,'Direction'),(8,'Map Visibility')]:
            action=menu.addAction(title);action.setCheckable(True);action.setChecked(column not in (2,5));self._table.setColumnHidden(column,column in (2,5))
            action.toggled.connect(lambda checked,c=column:self._table.setColumnHidden(c,not checked))
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setAlternatingRowColors(True)
        self._table.cellItemChanged.connect(self._on_item_changed)
        self._table.cellClicked.connect(self._on_click)
        self._table.cellDoubleClicked.connect(lambda r, c: self._edit() if c!=8 else None)
        self._table.visibility_key_requested.connect(self._toggle_visibility)
        self._table.currentCellChanged.connect(self._sync_browser_actions)
        layout.addWidget(self._table, stretch=1)

        self._detail = QLabel("")
        self._detail.setWordWrap(True)
        self._detail.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self._detail.setProperty("role", "card")
        self._detail.hide()
        layout.addWidget(self._detail)
        theme.subscribe(self._refresh_colors)
        self._sync_browser_actions()

    # ------------------------------------------------------------------ #
    def refresh(self):
        if self._changing_visibility:
            self._visibility_refresh.start(0)
            return
        selected=self._selected();show_detail=not self._detail.isHidden()
        checked={id(p) for p in self._checked()}
        expanded={id(p) for row,p in enumerate(self._rows) if self._table.topLevelItem(row).isExpanded()}
        self._table.blockSignals(True)
        self._table.setRowCount(0)
        self._rows = []
        if self.core.sequence:
            records=list(self.core.sequence.primers)
            if self._sort_column is not None:records.sort(key=self._sort_key,reverse=self._sort_reverse)
            for p in records:
                r = self._table.rowCount()
                self._table.insertRow(r)
                self._rows.append(p)
                chk = QTableWidgetItem()
                chk.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                chk.setCheckState(Qt.Checked if id(p) in checked else Qt.Unchecked)
                self._table.setItem(r, 0, chk)
                name = QTableWidgetItem(p.name)
                name.setFont(theme.ui_font(9,True))
                name.setForeground(QColor(theme.c('text')))
                self._table.setItem(r, 1, name)
                sq = QTableWidgetItem(p.sequence)
                sq.setFont(theme.mono_font(9))
                self._table.setItem(r, 2, sq)
                self._table.setItem(r, 3, QTableWidgetItem(str(p.length)))
                properties=oligo_properties(p.sequence)
                tm = QTableWidgetItem(f"{properties.tm:.1f}" if properties.tm is not None else '—')
                tm.setForeground(QColor(_tm_color(properties.tm) if properties.tm is not None else theme.c('text_dim')))
                self._table.setItem(r, 4, tm)
                gc = QTableWidgetItem(f"{properties.gc:.0f}" if properties.gc is not None else '—')
                gc.setForeground(QColor(_gc_color(properties.gc) if properties.gc is not None else theme.c('text_dim')))
                self._table.setItem(r, 5, gc)
                site = f"{p.start + 1:,}–{p.end:,}" if p.is_bound else "not found"
                self._table.setItem(r, 6, QTableWidgetItem(site))
                d = QTableWidgetItem("→" if p.strand == 1 else "←")
                d.setTextAlignment(Qt.AlignCenter)
                self._table.setItem(r, 7, d)
                from ui.view_icons import view_icon
                shown=QTableWidgetItem();shown.setData(Qt.DecorationRole,view_icon('eye' if p.visible else 'eye_off'))
                shown.setData(Qt.AccessibleTextRole,'Shown' if p.visible else 'Hidden')
                shown.setToolTip('Hide primer on map and sequence' if p.visible else 'Show primer on map and sequence');self._table.setItem(r,8,shown)
                swatch=QTableWidgetItem();swatch.setData(Qt.DecorationRole,QColor(primer_color(p)))
                swatch.setToolTip(primer_color(p)+(' · custom color' if p.color else ' · strand default'));self._table.setItem(r,9,swatch)
                ordered='\n'.join(p.sequence[i:i+50] for i in range(0,min(len(p.sequence),300),50))
                if len(p.sequence)>300:ordered+='\n… Preview of first 300 bases; Copy Primer retains the complete oligo.'
                summary=f"Ordered primer (5′→3′)\n{ordered}\n{p.length} nt · Full oligo Tm: {f'{properties.tm:.1f} °C' if properties.tm is not None else 'unavailable'} · GC: {f'{properties.gc:.1f}%' if properties.gc is not None else 'unavailable'}"
                if properties.reason:summary+='\n'+properties.reason
                if p.description:summary+='\n'+p.description[:300]
                summary+='\nPrimary binding site only. Details provides a read-only sequence review.'
                self._table.add_details(r,summary,theme.mono_font(9));self._table.topLevelItem(r).setExpanded(id(p) in expanded)
                for column in range(1,8):
                    item=self._table.item(r,column);item.setToolTip(item.text() if column!=2 else '5′-'+p.sequence+'-3′')
                    if not p.visible:item.setForeground(QColor(theme.c('text_dim')))
        self._table.blockSignals(False)
        self._filter_rows()
        self.select_primer(selected)
        if show_detail and self._selected() is not None:self._show_detail(self._selected())

    def select_primer(self, primer, reveal=False):
        """Link a sequence-track selection by record identity, without navigation."""
        if reveal and any(p is primer and self._table.isRowHidden(i) for i,p in enumerate(self._rows)):
            self._filter.clear()
        row=next((i for i,p in enumerate(self._rows) if p is primer and not self._table.isRowHidden(i)),None)
        self._table.blockSignals(True)
        try:
            if row is None:self._table.clearSelection();self._table.setCurrentCell(-1,-1)
            else:self._table.setCurrentCell(row,1);self._table.selectRow(row)
        finally:self._table.blockSignals(False)
        self._detail.hide()
        self._sync_browser_actions()

    def _sort_key(self,p):
        return {0:lambda:not p.visible,1:lambda:p.name.casefold(),2:lambda:p.sequence,
            3:lambda:p.length,4:lambda:oligo_properties(p.sequence).tm if oligo_properties(p.sequence).tm is not None else float('inf'),5:lambda:oligo_properties(p.sequence).gc if oligo_properties(p.sequence).gc is not None else float('inf'),
            6:lambda:p.start if p.is_bound else float('inf'),7:lambda:p.strand,8:lambda:not p.visible,9:lambda:primer_color(p)}[self._sort_column]()

    def _sort_by(self,column):
        if column in (0,8):return
        self._sort_reverse=not self._sort_reverse if self._sort_column==column else False
        self._sort_column=column;self._table.horizontalHeader().setSortIndicatorShown(True)
        self._table.horizontalHeader().setSortIndicator(column,Qt.DescendingOrder if self._sort_reverse else Qt.AscendingOrder)
        self.refresh()

    def _filter_rows(self,*_):
        terms=self._filter.text().casefold().split();visible=0
        for row,p in enumerate(self._rows):
            hidden=not all(term in (p.name+' '+p.sequence).casefold() for term in terms)
            self._table.setRowHidden(row,hidden);visible+=not hidden
        checked=self._checked();checked_ids={id(p) for p in checked}
        hidden_checked=sum(1 for row,p in enumerate(self._rows) if self._table.isRowHidden(row) and id(p) in checked_ids)
        self._count.setText(f'{visible:,} of {len(self._rows):,}'+(f' · {len(checked)} selected'+(f' ({hidden_checked} hidden)' if hidden_checked else '') if checked else ''))
        row=self._table.currentRow()
        if row>=0 and self._table.isRowHidden(row):
            self._table.clearSelection();self._table.setCurrentCell(-1,-1);self._detail.hide()
        self._sync_browser_actions()

    def _sync_browser_actions(self):
        current=self._selected();source=self.core.sequence
        valid=current is not None and source is not None and any(primer is current for primer in source.primers)
        for action in (self._edit_action,self._delete_action,self._copy_action):action.setEnabled(valid)
        self._details_button.setEnabled(valid)
        self._color_action.setEnabled(bool(self._action_primers()));self._reset_color_action.setEnabled(any(p.color for p in self._action_primers()))

    def _refresh_colors(self):
        source=self.core.sequence
        current={id(p) for p in source.primers} if source is not None else set()
        if any(id(p) not in current or self._table.item(row,2).text()!=p.sequence for row,p in enumerate(self._rows)):
            self._visibility_refresh.start(0);return
        from ui.view_icons import view_icon
        blocked=self._table.blockSignals(True)
        try:
            for row,p in enumerate(self._rows):
                item=self._table.topLevelItem(row);properties=oligo_properties(p.sequence)
                for column in range(1,8):
                    color=theme.c('text') if p.visible else theme.c('text_dim')
                    if p.visible and column==4:color=_tm_color(properties.tm) if properties.tm is not None else theme.c('text_dim')
                    if p.visible and column==5:color=_gc_color(properties.gc) if properties.gc is not None else theme.c('text_dim')
                    item.setForeground(column,QColor(color))
                item.setData(8,Qt.DecorationRole,view_icon('eye' if p.visible else 'eye_off'))
                item.setData(9,Qt.DecorationRole,QColor(primer_color(p)))
                item.setToolTip(9,primer_color(p)+(' · custom color' if p.color else ' · strand default'))
        finally:self._table.blockSignals(blocked)
        if not self._detail.isHidden() and self._selected() is not None:
            start=self._detail.selectionStart();selected=self._detail.selectedText()
            self._show_detail(self._selected())
            if start>=0 and selected:self._detail.setSelection(start,len(selected.encode('utf-16-le'))//2)

    def _action_primers(self):
        if any(self._table.item(row,0).checkState()==Qt.Checked for row in range(len(self._rows))):return self._checked()
        primer=self._selected();source=self.core.sequence
        return [primer] if source is not None and any(item is primer for item in source.primers) else []

    def _choose_color(self):
        targets=self._action_primers()
        if not targets:return
        source=self.core.sequence
        color=QColorDialog.getColor(QColor(primer_color(targets[0])),self,'Primer Color')
        if color.isValid() and self.core.sequence is source:self.core.set_primer_color(targets,color.name())

    def _apply_color(self,color):
        self.core.set_primer_color(self._action_primers(),color)

    def _toggle_visibility(self,row):
        if not 0<=row<len(self._rows):return
        primer=self._rows[row]
        if self.core.sequence is None or not any(item is primer for item in self.core.sequence.primers):self._visibility_refresh.start(0);return
        self._changing_visibility=True
        try:self.core.set_primer_visibility([primer],not primer.visible)
        finally:self._changing_visibility=False
        self._visibility_refresh.start(0)

    def _set_matching_checks(self,checked):
        self._table.blockSignals(True)
        try:
            for row in range(len(self._rows)):
                if not checked or not self._table.isRowHidden(row):
                    self._table.item(row,0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        finally:self._table.blockSignals(False)
        self._filter_rows()

    def _inspect_selected(self):
        p=self._selected();source=self.core.sequence
        if p is None or source is None or not any(item is p for item in source.primers):return
        from ui.annotation_inspector import AnnotationInspector
        try:dialog=AnnotationInspector.for_primer(source,p,parent=self)
        except ValueError as error:QMessageBox.warning(self,'Primer Details',str(error));return
        try:dialog.exec()
        finally:dialog.deleteLater()

    def _selected(self) -> CorePrimer | None:
        row = self._table.currentRow()
        return self._rows[row] if 0 <= row < len(self._rows) and not self._table.isRowHidden(row) else None

    def _checked(self) -> list[CorePrimer]:
        selected={id(p) for r,p in enumerate(self._rows) if self._table.item(r,0).checkState()==Qt.Checked}
        # Display sorting/filtering must not change the existing PCR default pair.
        return [p for p in self.core.sequence.primers if id(p) in selected] if self.core.sequence else []

    def _on_item_changed(self, item):
        if item.column() == 0:
            self._filter_rows()

    def _apply_visibility(self,on=True):
        self.core.set_primer_visibility(self._action_primers(),on)

    def _set_all(self, on: bool):
        self.core.set_primer_visibility(self._rows,on)

    def _copy_selected(self):
        p=self._selected()
        if p is not None:QApplication.clipboard().setText(p.sequence)

    def _on_click(self, row, col):
        if col==8:self._toggle_visibility(row);return
        p = self._selected()
        if not p:
            return
        self._show_detail(p)
        self._details_button.setEnabled(True)
        if col not in (0,8) and p.is_bound:
            self.primer_activated.emit(p.start, p.end)

    def _show_detail(self, p: CorePrimer):
        mono = theme.mono_family()
        dim = theme.c("text_dim")
        colour = primer_color(p)
        site = f"{p.start + 1:,}–{p.end:,} ({'forward' if p.strand == 1 else 'reverse'})" if p.is_bound else "no binding site"
        properties=oligo_properties(p.sequence)
        oligo=escape(p.sequence[:80])+('…' if len(p.sequence)>80 else '')
        name=escape(p.name[:120])+('…' if len(p.name)>120 else '')
        tm=f'{properties.tm:.1f} °C' if properties.tm is not None else 'unavailable'
        gc=f'{properties.gc:.0f}%' if properties.gc is not None else 'unavailable'
        html = (
            f"<b style='color:{colour}'>{name}</b> &nbsp;<span style='color:{dim}'>{site}</span>"
            f"<br><span style='font-family:{mono};font-size:9pt'>5'-{oligo}-3'</span>"
            f"<br>Full oligo Tm <b>{tm}</b> &nbsp; GC <b>{gc}</b> &nbsp; {p.length} nt"
            f"<br><span style='color:{dim}'>Full ordered oligo properties. Use Analyze for secondary-structure calculations.</span>"
        )
        if properties.reason:html+=f"<br>{escape(properties.reason)}"
        if p.description:
            html += f"<br><span style='color:{dim}'>{escape(p.description[:240])}{'…' if len(p.description)>240 else ''}</span>"
        self._detail.setText(html)
        self._detail.show()

    # ------------------------------------------------------------------ #
    def _add(self):
        if not self.core.sequence:
            return
        source = self.core.sequence
        dlg = PrimerEditDialog(parent=self, sequence=source)
        if dlg.exec() == QDialog.Accepted:
            if self.core.sequence is not source:return
            name, seq, desc = dlg.values()
            if len(seq) < 8:
                QMessageBox.warning(self, "Primer", "Sequence is too short.")
                return
            p = CorePrimer(name=name, sequence=seq, description=desc)
            if hasattr(dlg, 'selected_binding_site'):
                site = dlg.selected_binding_site()
                if site:p.start,p.end,p.strand = site
                self.core.add_primer(p, locate=False)
            else:self.core.add_primer(p)
            if not p.is_bound:
                QMessageBox.information(self, "Primer", "Primer added, but no binding site was found on this sequence.")

    def _edit(self):
        p = self._selected()
        if not p:
            return
        self._edit_primer(p)

    def _edit_primer(self, p):
        p = next((item for item in self.core.sequence.primers if item is p), None) if self.core.sequence else None
        if not p:return
        index=next(index for index,item in enumerate(self.core.sequence.primers) if item is p)
        site=None
        if self._seq_viewer is not None:
            canvas=self._seq_viewer.canvas()
            if canvas._active_primer is p:site=canvas._active_primer_site
        dlg = PrimerEditDialog(primer=p, parent=self,sequence=self.core.sequence,site=site)
        source = self.core.sequence
        chosen = None
        try:
            if dlg.exec()!=QDialog.Accepted:return
            name,seq,desc=dlg.values()
            if self.core.sequence is not source or not any(item is p for item in source.primers):return
            if hasattr(dlg, 'selected_binding_site'):chosen=dlg.selected_binding_site()
        finally:dlg.deleteLater()
        from copy import deepcopy
        updated=deepcopy(p)
        updated.name,updated.description,updated.sequence=name,desc,seq
        if seq != p.sequence:
            if hasattr(dlg, 'selected_binding_site'):
                updated.start,updated.end,updated.strand=chosen or (-1,-1,1)
            elif self.core.sequence.hybridization.get("enabled",False):
                from core.hybridization import relocate_primer
                relocate_primer(self.core.sequence,updated)
            else:updated.locate(self.core.seq_str,self.core.sequence.is_circular)
            updated.compute_tm()
        self.core.update_primer(p,updated)
        if self._seq_viewer is not None:
            canvas=self._seq_viewer.canvas();edited=self.core.sequence.primers[index]
            if edited.is_bound:canvas._select_primer(edited,scroll=False)
            else:
                canvas._clear_annotation_selection();canvas._sel=None;canvas._emit_selection()
                canvas.selection_notice.emit("Primer updated; no binding site was found.")

    def _delete(self):
        p = self._selected()
        if p:
            self.core.remove_primer(p)

    def _import_features(self):
        if not self.core.sequence:
            return
        n = self.import_primer_bind_features()
        QMessageBox.information(self, "Import", f"Imported {n} primer(s) from primer_bind features.")

    def import_primer_bind_features(self) -> int:
        seq = self.core.sequence
        existing = {p.sequence.upper() for p in seq.primers}
        n = 0
        for f in seq.features:
            if f.type != "primer_bind":
                continue
            s = seq.subsequence(f.start, f.end, f.strand)
            if not s or s.upper() in existing:
                continue
            p = CorePrimer(name=f.label, sequence=s, start=f.start, end=f.end, strand=f.strand)
            p.compute_tm()
            seq.primers.append(p)
            existing.add(s.upper())
            n += 1
        if n:
            self.core.primers_modified()
        return n

    def _from_selection(self):
        viewer = self._seq_viewer
        rng = viewer.get_selected_range() if viewer else None
        if not rng or not self.core.sequence:
            QMessageBox.information(self, "Primer", "Select 15–40 bases in the sequence first.")
            return
        s, e = rng
        if e - s > 60:
            QMessageBox.information(self, "Primer", "Selection too long for a primer (max 60 nt).")
            return
        sub = self.core.sequence.seq[s:e]
        source = self.core.sequence
        dlg = PrimerEditDialog(CorePrimer(name=f"Primer_{s + 1}", sequence=sub), parent=self, sequence=source)
        if dlg.exec() == QDialog.Accepted:
            if self.core.sequence is not source:return
            name, seq_, desc = dlg.values()
            p = CorePrimer(name=name, sequence=seq_, description=desc)
            if hasattr(dlg, 'selected_binding_site'):
                site=dlg.selected_binding_site()
                if site:p.start,p.end,p.strand=site
                self.core.add_primer(p,locate=False)
            else:self.core.add_primer(p)

    def _pcr(self):
        checked = self._checked() or ([self._selected()] if self._selected() else [])
        fwd = next((p for p in checked if p.strand == 1 and p.is_bound), None)
        rev = next((p for p in checked if p.strand == -1 and p.is_bound), None)
        self.pcr_requested.emit(fwd, rev)


# ====================================================================== #
class _DesignTab(QWidget):
    pair_selected = Signal(int, int)

    def __init__(self, core, my_primers: _MyPrimersTab, parent=None):
        super().__init__(parent)
        self.core = core
        self.engine = PrimerDesignEngine(core)
        self._pairs: list[PrimerPair] = []
        self._seq_viewer = None
        self._my = my_primers
        self._build_ui()

    def set_sequence_viewer(self, viewer):
        self._seq_viewer = viewer

    def _build_ui(self):
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        inner = QWidget()
        layout = QVBoxLayout(inner)

        region_group = QGroupBox("Target region (primers flank this)")
        rl = QVBoxLayout(region_group)
        row = QHBoxLayout()
        row.addWidget(QLabel("Start:"))
        self._start = QSpinBox(); self._start.setRange(1, 10_000_000)
        row.addWidget(self._start)
        row.addWidget(QLabel("End:"))
        self._end = QSpinBox(); self._end.setRange(1, 10_000_000)
        row.addWidget(self._end)
        btn_use = QPushButton("Use selection")
        btn_use.clicked.connect(self._use_selection)
        row.addWidget(btn_use)
        row.addStretch()
        rl.addLayout(row)
        layout.addWidget(region_group)

        params = QGroupBox("Design parameters")
        form = QFormLayout(params)
        self._optimal_tm = QDoubleSpinBox(); self._optimal_tm.setRange(45, 75); self._optimal_tm.setValue(60.0)
        self._optimal_tm.setSuffix(" °C")
        form.addRow("Optimal Tm:", self._optimal_tm)
        len_row = QHBoxLayout()
        self._min_len = QSpinBox(); self._min_len.setRange(15, 40); self._min_len.setValue(18)
        self._max_len = QSpinBox(); self._max_len.setRange(15, 40); self._max_len.setValue(28)
        len_row.addWidget(self._min_len); len_row.addWidget(QLabel("–")); len_row.addWidget(self._max_len)
        form.addRow("Primer length:", len_row)
        self._window = QSpinBox(); self._window.setRange(20, 1000); self._window.setValue(150)
        self._window.setSuffix(" bp")
        form.addRow("Search window:", self._window)
        btn = QPushButton("Design Primers")
        btn.setProperty("primary", "true")
        btn.clicked.connect(self._on_design)
        form.addRow("", btn)
        layout.addWidget(params)

        res = QGroupBox("Candidate pairs")
        rl2 = QVBoxLayout(res)
        self._table = QTableWidget(0, 7)
        self._table.setHorizontalHeaderLabels(["#", "Forward", "Reverse", "Tm F", "Tm R", "Amplicon", "Issues"])
        hh = self._table.horizontalHeader()
        hh.setSectionResizeMode(1, QHeaderView.Stretch)
        hh.setSectionResizeMode(2, QHeaderView.Stretch)
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.setMinimumHeight(160)
        self._table.itemSelectionChanged.connect(self._on_pair_selected)
        rl2.addWidget(self._table)
        b_row = QHBoxLayout()
        b_add = QPushButton("Add pair to My Primers")
        b_add.clicked.connect(self._add_pair)
        b_row.addWidget(b_add)
        b_row.addStretch()
        rl2.addLayout(b_row)
        layout.addWidget(res)

        det = QGroupBox("Details")
        dl = QVBoxLayout(det)
        self._detail = QTextEdit()
        self._detail.setReadOnly(True)
        self._detail.setFont(theme.mono_font(9))
        self._detail.setMinimumHeight(160)
        dl.addWidget(self._detail)
        layout.addWidget(det)
        layout.addStretch()

        scroll.setWidget(inner)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addWidget(scroll)

    def refresh(self):
        if self.core.sequence:
            n = max(1, len(self.core.sequence))
            self._start.setMaximum(n)
            self._end.setMaximum(n)

    def _use_selection(self):
        rng = self._seq_viewer.get_selected_range() if self._seq_viewer else None
        if rng:
            self._start.setValue(rng[0] + 1)
            self._end.setValue(rng[1])

    def _on_design(self):
        if not self.core.sequence:
            return
        QApplication.setOverrideCursor(Qt.WaitCursor)
        try:
            pairs = self.engine.design_primers(
                target_start=self._start.value() - 1, target_end=self._end.value(),
                min_len=self._min_len.value(), max_len=self._max_len.value(),
                optimal_tm=self._optimal_tm.value(), search_window=self._window.value(),
            )
        finally:
            QApplication.restoreOverrideCursor()
        self._pairs = pairs
        self._table.setRowCount(0)
        for i, pair in enumerate(pairs):
            r = self._table.rowCount()
            self._table.insertRow(r)
            self._table.setItem(r, 0, QTableWidgetItem(str(i + 1)))
            f = QTableWidgetItem(pair.forward.sequence); f.setFont(theme.mono_font(9))
            rv = QTableWidgetItem(pair.reverse.sequence); rv.setFont(theme.mono_font(9))
            self._table.setItem(r, 1, f)
            self._table.setItem(r, 2, rv)
            tf = QTableWidgetItem(f"{pair.forward.tm_nn:.1f}"); tf.setForeground(QColor(_tm_color(pair.forward.tm_nn)))
            tr = QTableWidgetItem(f"{pair.reverse.tm_nn:.1f}"); tr.setForeground(QColor(_tm_color(pair.reverse.tm_nn)))
            self._table.setItem(r, 3, tf)
            self._table.setItem(r, 4, tr)
            self._table.setItem(r, 5, QTableWidgetItem(f"{pair.amplicon_size:,} bp"))
            n_issues = len(pair.issues)
            it = QTableWidgetItem(f"{n_issues} issue{'s' if n_issues != 1 else ''}" if n_issues else "OK")
            it.setForeground(QColor(theme.c("warning") if n_issues else theme.c("success")))
            self._table.setItem(r, 6, it)
        if not pairs:
            self._detail.setText("No primer pairs found. Widen the search window or relax Tm/length.")

    def _on_pair_selected(self):
        row = self._table.currentRow()
        if row < 0 or row >= len(self._pairs):
            return
        pair = self._pairs[row]
        self._detail.setText(
            f"{pair.forward.report()}\n\n{pair.reverse.report()}\n\n"
            f"Cross-dimer: {pair.cross_dimer.summary()}\n"
            f"Amplicon: {pair.amplicon_size:,} bp\nTm difference: {pair.tm_diff:.1f} °C")
        self.pair_selected.emit(pair.forward.start, pair.reverse.end)

    def _add_pair(self):
        row = self._table.currentRow()
        if row < 0 or row >= len(self._pairs) or not self.core.sequence:
            return
        pair = self._pairs[row]
        base = f"{self.core.sequence.name}"[:12]
        f = CorePrimer(name=f"{base}_F{pair.forward.start + 1}", sequence=pair.forward.sequence,
                       start=pair.forward.start, end=pair.forward.end, strand=1)
        r = CorePrimer(name=f"{base}_R{pair.reverse.end}", sequence=pair.reverse.sequence,
                       start=pair.reverse.start, end=pair.reverse.end, strand=-1)
        self.core.add_primer(f, locate=False)
        self.core.add_primer(r, locate=False)


# ====================================================================== #
class _AnalyzeTab(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        g = QGroupBox("Analyze any primer sequence")
        gl = QVBoxLayout(g)
        r1 = QHBoxLayout()
        self._s1 = QLineEdit(); self._s1.setPlaceholderText("Primer 1 (5'→3')"); self._s1.setFont(theme.mono_font(10))
        r1.addWidget(self._s1, 1)
        gl.addLayout(r1)
        r2 = QHBoxLayout()
        self._s2 = QLineEdit(); self._s2.setPlaceholderText("Primer 2 (optional, for cross-dimer)"); self._s2.setFont(theme.mono_font(10))
        r2.addWidget(self._s2, 1)
        b = QPushButton("Analyze"); b.setProperty("primary", "true"); b.clicked.connect(self._analyze)
        r2.addWidget(b)
        gl.addLayout(r2)
        self._out = QTextEdit(); self._out.setReadOnly(True); self._out.setFont(theme.mono_font(9))
        gl.addWidget(self._out, 1)
        layout.addWidget(g)

    def _analyze(self):
        from primer_design.advanced_analysis import analyze_oligos
        try:self._out.setPlainText(analyze_oligos(self._s1.text(),self._s2.text()))
        except (ValueError,ImportError) as exc:self._out.setPlainText(str(exc))


# ====================================================================== #
class PrimerPanel(QWidget):
    primer_selected = Signal(int, int, str)
    pcr_requested = Signal(object, object)

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self._seq_viewer = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self._tabs = QTabWidget()
        self.my_primers = _MyPrimersTab(core_engine)
        self.my_primers.primer_activated.connect(lambda s, e: self.primer_selected.emit(s, e, "primer"))
        self.my_primers.pcr_requested.connect(self.pcr_requested)
        self.design = _DesignTab(core_engine, self.my_primers)
        self.design.pair_selected.connect(lambda s, e: self.primer_selected.emit(s, e, "amplicon"))
        self.analyze = _AnalyzeTab()
        self._tabs.addTab(self.my_primers, "My Primers")
        self._tabs.addTab(self.design, "Design")
        self._tabs.addTab(self.analyze, "Analyze")
        layout.addWidget(self._tabs)
        core_engine.subscribe("sequence_loaded", lambda s: self.refresh())
        core_engine.subscribe("primers_changed", lambda p: self.my_primers.refresh())
        core_engine.subscribe("sequence_edited", lambda s, c=None: self.my_primers.refresh())

    def set_sequence_viewer(self, viewer):
        self._seq_viewer = viewer
        self.design.set_sequence_viewer(viewer)
        self.my_primers._seq_viewer = viewer

    def refresh(self):
        self.my_primers.refresh()
        self.design.refresh()
