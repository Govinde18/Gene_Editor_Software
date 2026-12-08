"""Read-only cloning primer review with explicit tail and annealing segments."""
from html import escape
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog,QWidget,QVBoxLayout,QHBoxLayout,QLabel,QPlainTextEdit,QTabWidget,QPushButton,QApplication
from core.designed_primer_review import primer_review


def inspect_designed_primer(owner,row=None):
    if not owner._workflow._current_preview():return
    primers=getattr(owner,'_planned_primers',[]);contexts=getattr(owner,'_primer_contexts',[])
    row=owner._primers.currentRow() if row is None else row
    if row<0 and primers:row=0
    if not 0<=row<len(primers) or len(contexts)!=len(primers):return
    try:dialog=CloningPrimerDialog(primers[row],*contexts[row],parent=owner)
    except ValueError as error:owner._result.setPlainText(str(error));return
    try:dialog.exec()
    finally:dialog.deleteLater()

class CloningPrimerDialog(QDialog):
    def __init__(self,primer,template_name='',template_sequence='',strand=1,parent=None):
        super().__init__(parent);e=primer_review(primer,template_name,template_sequence,strand);self.evidence=e
        self.setWindowTitle('Designed Primer — Read Only');self.resize(900,680)
        layout=QVBoxLayout(self);notice=QLabel('Read-only design review. 5′ tail and template-binding segment are shown separately.');notice.setWordWrap(True);layout.addWidget(notice)
        summary=QLabel();summary.setTextFormat(Qt.RichText);summary.setWordWrap(True);summary.setTextInteractionFlags(Qt.NoTextInteraction)
        # This wrapped color key is decorative; copy buttons and the plain-text
        # Details tab retain the exact oligo without visual wrapping characters.
        wrap=lambda s:'\u200b'.join(escape(s[i:i+10]) for i in range(0,len(s),10))
        import ui.theme as theme
        title=escape(e['name'][:120])+('…' if len(e['name'])>120 else '')
        summary.setText('<b>'+title+'</b><br><span style="font-family:'+escape(theme.mono_family())+'">5′–<span style="color:#d37724">'+wrap(e['tail'])+'</span><span style="color:#3686d9">'+wrap(e['annealing'])+'</span>–3′</span><br>Orange: added tail · Blue: template-binding segment')
        layout.addWidget(summary);self._binding_site_review=None;self.site_review_button=None;self.site_review_status=None
        if e['template']:
            controls=QHBoxLayout();self.site_review_button=QPushButton('Review Binding Sites…');self.site_review_button.clicked.connect(self.review_binding_sites);controls.addWidget(self.site_review_button)
            self.site_review_status=QLabel(f'Prepared linear template · all {len(e["annealing"])} planned annealing bases required.');self.site_review_status.setTextFormat(Qt.PlainText);self.site_review_status.setWordWrap(True);controls.addWidget(self.site_review_status,1);layout.addLayout(controls)
            if len(e['annealing'])>100:self.site_review_button.setEnabled(False);self.site_review_status.setText('Alternate-site review supports up to 100 annealing bases; the planned binding view remains available.')
        self.tabs=QTabWidget();layout.addWidget(self.tabs,1)
        self.details=QPlainTextEdit();self.details.setReadOnly(True);self.details.setPlainText(e['details']);self.tabs.addTab(self.details,'Primer Details')
        if e['template']:
            from core.sequence import Sequence
            from core.primers import Primer
            from ui.cloning_preview import CloningPreview
            self.binding=CloningPreview(coordinate_input=False)
            model=Sequence(name=e['template_name'] or 'Prepared template',seq=e['template'],topology='linear',primers=[Primer(name=e['name'],sequence=e['full'],start=e['start'],end=e['end'],strand=e['strand'])])
            from core.primer_duplex import primer_duplex
            from ui.primer_duplex_view import PrimerDuplexView
            page=QWidget();duplex_layout=QVBoxLayout(page)
            self.duplex=PrimerDuplexView(page);self.duplex.set_bases(primer_duplex(model,model.primers[0]))
            position=QLabel(f'Planned binding site: {e["start"]+1:,}–{e["end"]:,} · {"forward" if e["strand"]==1 else "reverse"} · prepared linear template')
            position.setWordWrap(True);duplex_layout.addWidget(position);duplex_layout.addWidget(self.duplex)
            selection_row=QHBoxLayout();self.copy_selection=QPushButton('Copy Selected Bases');self.copy_selection.setEnabled(False)
            self.copy_selection.clicked.connect(lambda:QApplication.clipboard().setText(self.duplex.selected_text()) if self.duplex.selected_text() else None)
            self.selection_status=QLabel('Select primer bases with the mouse or Shift + arrow keys.')
            self.selection_status.setWordWrap(True)
            def selected(text):
                self.copy_selection.setEnabled(bool(text))
                self.selection_status.setText(f'{len(text):,} primer bases selected · ordered 5′→3′' if text else 'Select primer bases with the mouse or Shift + arrow keys.')
            self.duplex.selection_changed.connect(selected)
            selection_row.addWidget(self.copy_selection);selection_row.addWidget(self.selection_status,1);duplex_layout.addLayout(selection_row)
            scope=QLabel(f'{len(e["tail"]):,} added tail bases · {len(e["annealing"]):,} planned annealing bases. Green bases match this prepared template; the raised tail is shown as unpaired. This is literal planned-site evidence, not a folded-duplex or specificity prediction.')
            scope.setWordWrap(True);scope.setProperty('role','dim');duplex_layout.addWidget(scope);duplex_layout.addStretch()
            self.tabs.insertTab(0,page,'Primer Duplex');self.tabs.setCurrentWidget(page)
            self.binding.map.set_sequence(model);self.binding.sync_source();self.binding._primer_row(0,0)
            self.tabs.addTab(self.binding,'Template Binding')
        row=QHBoxLayout()
        for label,key in [('Copy Primer','full'),('Copy Tail','tail'),('Copy Annealing Segment','annealing'),('Copy Details','details')]:
            button=QPushButton(label);button.setEnabled(bool(e[key]));button.clicked.connect(lambda checked=False,key=key:QApplication.clipboard().setText(self.evidence[key]));row.addWidget(button)
        row.addStretch();close=QPushButton('Close');close.clicked.connect(self.reject);row.addWidget(close);layout.addLayout(row)

    def review_binding_sites(self):
        if self.site_review_button is None or not self.site_review_button.isEnabled():return
        if self._binding_site_review is None:
            from types import SimpleNamespace
            from core.designed_binding_review import review_designed_binding
            e=self.evidence
            # Reconstruct from the captured text, never from a mutable live plan.
            snapshot=SimpleNamespace(name=e['name'],sequence=e['full'],overlap_region=e['tail'],annealing_region=e['annealing'],tm_annealing=e['tm_annealing'],tm_full=e['tm_full'])
            try:self._binding_site_review=review_designed_binding(snapshot,e['template_name'],e['template'],e['strand'])
            except ValueError as error:self.site_review_status.setText(str(error));return
        evidence=self._binding_site_review
        from ui.annotation_inspector import AnnotationInspector
        dialog=AnnotationInspector.from_binding_review(evidence.binding,self);dialog.notice.setText(evidence.scope+' The designed tail and annealing partition are unchanged.');dialog.notice.setWordWrap(True)
        self.site_review_status.setText(f'{evidence.binding.matching_sites:,} calculated sites on this prepared template.' if evidence.binding.matching_sites else evidence.binding.status)
        try:dialog.exec()
        finally:dialog.deleteLater()
