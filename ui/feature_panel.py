"""Inline feature records with independent action selection and visibility."""

from __future__ import annotations
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QFormLayout, QFrame,
    QTableWidget, QTableWidgetItem, QPushButton, QLineEdit, QToolButton,
    QComboBox, QSpinBox, QColorDialog, QHeaderView, QAbstractItemView,
    QDialog, QDialogButtonBox, QLabel, QTextEdit, QGraphicsDropShadowEffect,QCheckBox,QMessageBox,QMenu,
)
from PySide6.QtCore import Qt, Signal, QPoint,QTimer
from PySide6.QtGui import QColor, QBrush

import ui.theme as theme
from core.features import Feature, FEATURE_COLORS


class FeatureEditDialog(QDialog):
    def __init__(self, feature: Feature = None, seq_len: int = 10_000_000,
                 parent=None, default_range: tuple[int, int] | None = None):
        super().__init__(parent)
        self.setWindowTitle("Edit Feature" if feature else "Add Feature")
        self.setMinimumWidth(380)
        self._feature = feature
        self._color = (feature.color if feature else None) or FEATURE_COLORS["misc_feature"]
        self._seq_len = max(1, seq_len)
        self._build_ui()
        if feature:
            self._populate(feature)
        elif default_range:
            self._start.setValue(default_range[0] + 1)
            self._end.setValue(default_range[1])

    def _build_ui(self):
        layout = QVBoxLayout(self)
        form = QFormLayout()

        self._name = QLineEdit()
        form.addRow("Name:", self._name)

        self._type = QComboBox()
        self._type.addItems(sorted(k for k in FEATURE_COLORS if k != "default"))
        self._type.setEditable(True)
        self._type.setCurrentText("misc_feature")
        self._type.currentTextChanged.connect(self._type_changed)
        form.addRow("Type:", self._type)

        rng = QHBoxLayout()
        self._start = QSpinBox(); self._start.setRange(1, self._seq_len)
        self._end = QSpinBox(); self._end.setRange(1, self._seq_len)
        rng.addWidget(self._start); rng.addWidget(QLabel("to")); rng.addWidget(self._end)
        form.addRow("Range (1-based):", rng)

        self._strand = QComboBox()
        self._strand.addItems(["Forward (+)", "Reverse (−)"])
        form.addRow("Strand:", self._strand)

        color_row = QHBoxLayout()
        self._color_btn = QPushButton("Choose colour…")
        self._color_btn.clicked.connect(self._pick_color)
        self._color_preview = QLabel("      ")
        self._color_preview.setStyleSheet(f"background:{self._color}; border-radius:3px;")
        color_row.addWidget(self._color_preview)
        color_row.addWidget(self._color_btn)
        color_row.addStretch()
        form.addRow("Colour:", color_row)

        self._notes = QTextEdit()
        self._notes.setMaximumHeight(70)
        form.addRow("Notes:", self._notes)
        self._parts=QLineEdit();self._parts.setPlaceholderText("Coding-order parts, e.g. 1..90,90..180")
        form.addRow("Joined location:",self._parts)
        self._codon_start=QSpinBox();self._codon_start.setRange(1,3)
        form.addRow("First codon starts at:",self._codon_start)
        self._number_start=QSpinBox();self._number_start.setRange(1,1_000_000)
        form.addRow("Residue numbering starts at:",self._number_start)
        self._slippage=QCheckBox("Ribosomal slippage (requires ordered joined parts)")
        form.addRow(self._slippage)
        self._exceptions=QTextEdit();self._exceptions.setMaximumHeight(65)
        self._exceptions.setPlaceholderText("One override per line: (pos:4..6,aa:Sec)\nReverse: (pos:complement(4..6),aa:Sec)")
        form.addRow("Translation exceptions:",self._exceptions)

        layout.addLayout(form)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _type_changed(self, t: str):
        if self._feature is None and t in FEATURE_COLORS:
            self._color = FEATURE_COLORS[t]
            self._color_preview.setStyleSheet(f"background:{self._color}; border-radius:3px;")

    def _populate(self, feat: Feature):
        self._name.setText(feat.name)
        idx = self._type.findText(feat.type)
        if idx >= 0:
            self._type.setCurrentIndex(idx)
        else:
            self._type.setCurrentText(feat.type)
        self._start.setValue(feat.start + 1)
        self._end.setValue(feat.end)
        self._strand.setCurrentIndex(0 if feat.strand == 1 else 1)
        self._notes.setPlainText(feat.notes)
        self._parts.setText(','.join(f"{a+1}..{b}" for a,b in feat.parts))
        def first(key,default):
            value=feat.qualifiers.get(key,default)
            return value[0] if isinstance(value,list) and value else value
        try:self._codon_start.setValue(int(first("codon_start",1)));self._number_start.setValue(int(first("gge_translation_number_start",1)))
        except (TypeError,ValueError):pass
        self._slippage.setChecked("ribosomal_slippage" in feat.qualifiers or "ribosomal slippage" in str(feat.qualifiers.get("exception","")).lower())
        value=feat.qualifiers.get("transl_except",[])
        self._exceptions.setPlainText('\n'.join(value) if isinstance(value,list) else value)
        self._color_preview.setStyleSheet(f"background:{self._color}; border-radius:3px;")

    def _pick_color(self):
        c = QColorDialog.getColor(QColor(self._color), self)
        if c.isValid():
            self._color = c.name()
            self._color_preview.setStyleSheet(f"background:{self._color}; border-radius:3px;")

    def get_feature(self) -> Feature:
        start = self._start.value() - 1
        end = max(self._end.value(), start + 1)
        base = self._feature.copy() if self._feature else Feature()
        base.name = self._name.text().strip() or self._type.currentText()
        base.type = self._type.currentText().strip() or "misc_feature"
        base.start, base.end = start, end
        base.strand = 1 if self._strand.currentIndex() == 0 else -1
        base.color = self._color
        base.notes = self._notes.toPlainText().strip()
        import re
        if self._parts.text().strip():
            parts=[]
            for item in self._parts.text().split(','):
                m=re.fullmatch(r"\s*(\d+)\.\.(\d+)\s*",item)
                if not m:raise ValueError("Enter joined parts as start..end, in coding order")
                a,b=int(m[1])-1,int(m[2])
                if not 0<=a<b<=self._seq_len:raise ValueError("Joined part is outside this document")
                parts.append([a,b])
            base.parts=parts;base.start=min(a for a,b in parts);base.end=max(b for a,b in parts)
        else:base.parts=[]
        base.qualifiers.pop("gge_translation_review",None)
        for key,value,default in (("codon_start",self._codon_start.value(),1),("gge_translation_number_start",self._number_start.value(),1)):
            if value!=default or key in base.qualifiers:base.qualifiers[key]=str(value)
        if self._slippage.isChecked():
            if not base.parts:raise ValueError("Specify joined coding-order parts for ribosomal slippage")
            base.qualifiers["ribosomal_slippage"]=""
        else:
            base.qualifiers.pop("ribosomal_slippage",None)
            value=base.qualifiers.get("exception","")
            if isinstance(value,str) and "ribosomal slippage" in value.lower():
                value=re.sub("ribosomal slippage","",value,flags=re.I).strip(" ;,")
                if value:base.qualifiers["exception"]=value
                else:base.qualifiers.pop("exception",None)
        exceptions=[s.strip() for s in self._exceptions.toPlainText().splitlines() if s.strip()]
        if exceptions:
            base.qualifiers["transl_except"]=exceptions
            from smart_tools.translation_exceptions import exception_map
            exception_map(base,self._seq_len)
        else:base.qualifiers.pop("transl_except",None)
        return base

    def accept(self):
        try:self.get_feature()
        except (ValueError,TypeError) as exc:QMessageBox.warning(self,"Check feature",str(exc));return
        super().accept()


class FeaturePanel(QWidget):
    feature_selected = Signal(object)     # Feature | None
    goto_requested = Signal(int, int)     # start, end

    def __init__(self, core_engine, parent=None):
        super().__init__(parent)
        self.core = core_engine
        self._seq_viewer = None
        self._changing_visibility=False
        self._checked_ids=set()
        self._refresh_timer=QTimer(self);self._refresh_timer.setSingleShot(True);self._refresh_timer.timeout.connect(self.refresh)
        self._build_ui()
        core_engine.subscribe("sequence_loaded", self._sequence_loaded)
        core_engine.subscribe("sequence_edited", lambda s, c=None: self.refresh())
        core_engine.subscribe("features_changed", lambda f: self.refresh())

    def set_sequence_viewer(self, viewer):
        self._seq_viewer = viewer

    def _sequence_loaded(self,*args):
        self._checked_ids.clear();self.refresh()

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(6, 6, 6, 6)
        layout.setSpacing(6)

        tb=QHBoxLayout()
        self._search=QLineEdit();self._search.setPlaceholderText('Find features');self._search.setClearButtonEnabled(True)
        self._search.setFixedWidth(180);self._search.textChanged.connect(self.refresh);tb.addWidget(self._search)
        self._actions_button=QToolButton();self._actions_button.setText('Actions');self._actions_button.setPopupMode(QToolButton.InstantPopup)
        self._actions_button.setToolTip('Actions use checked features, including filtered-out records. With no checkboxes selected, actions use the highlighted row.')
        menu=QMenu(self._actions_button);self._actions_button.setMenu(menu)
        self._add_action=menu.addAction('Add Feature…');self._add_action.triggered.connect(self._add_feature)
        self._edit_action=menu.addAction('Edit Feature…');self._edit_action.triggered.connect(self._edit_action_feature)
        self._delete_action=menu.addAction('Delete Features');self._delete_action.triggered.connect(self._delete_feature)
        menu.addSeparator()
        self._show_action=menu.addAction('Show Selected Features');self._show_action.triggered.connect(lambda:self._apply_visibility(True))
        self._hide_action=menu.addAction('Hide Selected Features');self._hide_action.triggered.connect(lambda:self._apply_visibility(False))
        menu.addSeparator()
        self._select_all_action=menu.addAction('Select All Matching Features');self._select_all_action.triggered.connect(self._select_all_matching)
        self._clear_action=menu.addAction('Clear Selection');self._clear_action.triggered.connect(self._clear_checked)
        self._edit_action.setEnabled(False);self._delete_action.setEnabled(False)
        tb.addWidget(self._actions_button);tb.addStretch();layout.addLayout(tb)

        from ui.feature_record_tree import FeatureRecordTree
        self._table=FeatureRecordTree(self)
        hh=self._table.header();hh.setSectionResizeMode(0,QHeaderView.Stretch)
        for column in range(1,6):hh.setSectionResizeMode(column,QHeaderView.ResizeToContents)
        hh.setStretchLastSection(False);hh.setSectionResizeMode(6,QHeaderView.Fixed);self._table.setColumnWidth(6,36)
        self._table.headerItem().setToolTip(6,'Feature visibility — independent of selection')
        self._table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self._table.setSelectionMode(QAbstractItemView.SingleSelection)
        self._table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self._table.itemSelectionChanged.connect(self._on_select)
        self._table.cellDoubleClicked.connect(lambda row,column:self._edit_feature() if column!=6 else None)
        self._table.visibility_requested.connect(self._toggle_visibility)
        self._table.cellItemChanged.connect(self._on_item_changed)
        self._table.details_requested.connect(self._render_details)
        layout.addWidget(self._table,1)
        self._count=QLabel('');self._count.setProperty('role','dim');tb.addWidget(self._count)
        self._rows=[]
        theme.subscribe(self._refresh_detail_theme)

    def _refresh_detail_theme(self):
        for row in range(self._table.rowCount()):
            self._table.blockSignals(True)
            self._table.set_feature_visible(row,self._rows[row].visible)
            self._table.blockSignals(False)
            if self._table.topLevelItem(row).isExpanded():self._render_details(row)

    def _render_details(self,row):
        if not 0<=row<len(self._rows):return
        feature=self._rows[row]
        if not self._is_current_feature(feature):return
        from ui.feature_details import card_text
        title,body=card_text(self.core.sequence,feature,theme.mono_family(),theme.c('text_dim'))
        self._table.show_details(row,body)

    def _is_expanded(self,feature):
        return any(item is feature and self._table.topLevelItem(row).isExpanded() for row,item in enumerate(self._rows))

    def refresh(self):
        if self._changing_visibility:return
        from PySide6.QtWidgets import QTreeWidgetItem
        from core.feature_summary import feature_regions
        expanded={id(feature) for row,feature in enumerate(self._rows) if self._table.topLevelItem(row).isExpanded()}
        selected=self._selected_feature_without_refresh()
        query=self._search.text().strip().casefold()
        self._table.blockSignals(True);self._table.clear();self._rows=[]
        source=self.core.sequence
        if source is None:self._checked_ids.clear()
        else:self._checked_ids.intersection_update(id(feature) for feature in source.features)
        if source is not None:
            for feature in source.features:
                label=feature.label
                if isinstance(label,(list,tuple)):label=label[0] if label else feature.type
                label=str(label or feature.type)
                if query and query not in label.casefold() and query not in feature.type.casefold():continue
                try:
                    regions=feature_regions(source,feature)
                    location=', '.join(f'{a+1:,}–{b:,}' for a,b in regions)
                    size=f'{sum(b-a for a,b in regions):,} bp'
                except (ValueError,TypeError):location='Review location';size='—'
                item=QTreeWidgetItem([label,location,size,'', {1:'→',-1:'←'}.get(feature.strand,'—'),feature.type])
                item.setData(0,Qt.UserRole,feature);item.setFlags(Qt.ItemIsEnabled|Qt.ItemIsSelectable|Qt.ItemIsUserCheckable)
                item.setCheckState(0,Qt.Checked if id(feature) in self._checked_ids else Qt.Unchecked)
                item.setToolTip(0,label+' — check to select for Actions; eye controls visibility');item.setToolTip(1,location)
                item.setData(3,Qt.DecorationRole,QColor(feature.color or '#888888'))
                font=theme.ui_font(9,True);item.setFont(0,font)
                row=len(self._rows);self._rows.append(feature);self._table.addTopLevelItem(item);self._table.add_detail_placeholder(row)
                if feature is selected:self._table.setCurrentItem(item);item.setSelected(True)
                if id(feature) in expanded:item.setExpanded(True)
            self._update_count()
        else:self._count.setText('0 features')
        self._table.blockSignals(False)
        self._refresh_detail_theme();self._sync_action_state()

    def _sync_action_state(self):
        targets=self._action_features()
        self._add_action.setEnabled(self.core.sequence is not None)
        self._edit_action.setEnabled(len(targets)==1);self._delete_action.setEnabled(bool(targets))
        self._delete_action.setText(f'Delete {len(targets)} Feature'+('s' if len(targets)!=1 else ''))
        self._show_action.setEnabled(any(not feature.visible for feature in targets))
        self._hide_action.setEnabled(any(feature.visible for feature in targets))
        self._select_all_action.setEnabled(bool(self._rows));self._clear_action.setEnabled(bool(self._checked_ids))
        self._update_count()

    def _update_count(self):
        total=len(self.core.sequence.features) if self.core.sequence is not None else 0
        text=f'{len(self._rows):,} of {total:,} features'
        if self._checked_ids:text+=f' · {len(self._checked_ids):,} selected'
        self._count.setText(text)

    def _action_features(self):
        source=self.core.sequence
        if source is None:return []
        checked=[feature for feature in source.features if id(feature) in self._checked_ids]
        if self._checked_ids:return checked
        feature=self._selected_feature_without_refresh()
        return [feature] if self._is_current_feature(feature) else []

    def _select_all_matching(self):
        self._checked_ids.update(id(feature) for feature in self._rows if self._is_current_feature(feature))
        self.refresh()

    def _clear_checked(self):
        self._checked_ids.clear();self._table.clearSelection();self._table.setCurrentItem(None);self.refresh()

    def _edit_action_feature(self):
        targets=self._action_features()
        if len(targets)==1:self._edit_feature(targets[0])

    def _apply_visibility(self,visible):
        self.core.set_feature_visibility(self._action_features(),visible)

    def _toggle_visibility(self,row):
        if not 0<=row<len(self._rows):return
        feature=self._rows[row]
        if not self._is_current_feature(feature):self._refresh_timer.start(0);return
        self._changing_visibility=True
        try:self.core.set_feature_visibility([feature],not feature.visible)
        finally:self._changing_visibility=False
        self._table.blockSignals(True)
        self._table.set_feature_visible(row,feature.visible)
        self._table.blockSignals(False);self._sync_action_state()

    def _selected_feature_without_refresh(self):
        items=self._table.selectedItems()
        if len(items)!=1:return None
        item=items[0]
        if item.parent() is not None:item=item.parent()
        row=self._table.indexOfTopLevelItem(item)
        return self._rows[row] if 0<=row<len(self._rows) else None

    def _is_current_feature(self,feature):
        return self.core.sequence is not None and any(item is feature for item in self.core.sequence.features)

    def _on_item_changed(self, item):
        if item.column() != 0:
            return
        row=item.row()
        if not 0<=row<len(self._rows):return
        feat=self._rows[row]
        if not self._is_current_feature(feat):self._refresh_timer.start(0);return
        if item.checkState()==Qt.Checked:self._checked_ids.add(id(feat))
        else:self._checked_ids.discard(id(feat))
        self._sync_action_state()

    def _selected_feature(self) -> Feature | None:
        rows=self._table.selectionModel().selectedRows()
        row=rows[0].row() if len(rows)==1 else -1
        if 0 <= row < len(self._rows):
            feature=self._rows[row]
            if self._is_current_feature(feature):return feature
            self._refresh_timer.start(0)
        return None

    def _on_select(self):
        feat = self._selected_feature()
        self._sync_action_state()
        self.feature_selected.emit(feat)

    def select_feature(self,feat,show_card=True):
        """Select the exact record; legacy show_card now expands inline details."""
        self._table.blockSignals(True);self._table.clearSelection()
        row=next((i for i,item in enumerate(self._rows) if item is feat),None)
        if row is not None and self._is_current_feature(feat):
            item=self._table.topLevelItem(row);self._table.setCurrentItem(item);item.setSelected(True)
            self._table.scrollToItem(item)
            if show_card:item.setExpanded(True)
        else:self._table.setCurrentItem(None)
        self._table.blockSignals(False)
        if row is not None and show_card:self._render_details(row)
        self._sync_action_state()

    def _goto_feature(self, feat):
        if self._is_current_feature(feat):
            self.goto_requested.emit(feat.start, feat.end)

    # ------------------------------------------------------------------ #
    def _add_feature(self):
        if not self.core.sequence:
            return
        rng = self._seq_viewer.get_selected_range() if self._seq_viewer else None
        dlg = FeatureEditDialog(seq_len=len(self.core.sequence), parent=self, default_range=rng)
        if dlg.exec() == QDialog.Accepted:
            self.core.add_feature(dlg.get_feature())

    def _edit_feature(self, feat: Feature | None = None):
        feat = feat or self._selected_feature()
        if not self._is_current_feature(feat):
            return
        dlg = FeatureEditDialog(feature=feat, seq_len=len(self.core.sequence), parent=self)
        if dlg.exec() == QDialog.Accepted:
            new = dlg.get_feature()
            show_card=self._is_expanded(feat)
            saved=self.core.update_feature(feat, new)
            self.select_feature(saved, show_card=show_card)

    def _delete_feature(self):
        self.core.remove_features(self._action_features())
