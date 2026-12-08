"""Immutable annotation details for read-only map/sequence previews."""
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog,QVBoxLayout,QHBoxLayout,QLabel,QTabWidget,QPlainTextEdit,QPushButton,QApplication
import ui.theme as theme


def _reference_segments(sequence,ranges):
    if sequence is None or not ranges:raise ValueError('No recorded reference interval is available.')
    if any(type(a) is not int or type(b) is not int or not 0<=a<b<=len(sequence) for a,b in ranges):raise ValueError('Recorded annotation coordinates are outside this DNA.')
    return ''.join(sequence.seq[a:b] for a,b in ranges)


class AnnotationInspector(QDialog):
    def __init__(self,title,details,reference='',oligo='',parent=None):
        super().__init__(parent);self.setWindowTitle(title);self.resize(740,560)
        # Only immutable text is retained. No editing engine or source record is held.
        self.reference_text=reference;self.oligo_text=oligo
        layout=QVBoxLayout(self);notice=self.notice=QLabel('Read-only snapshot. Edit annotations in the document editor.');notice.setTextFormat(Qt.PlainText);layout.addWidget(notice)
        self.tabs=QTabWidget();layout.addWidget(self.tabs,1)
        self.details=QPlainTextEdit();self.details.setReadOnly(True);self.details.setPlainText(details);self.tabs.addTab(self.details,'Details')
        self.reference=QPlainTextEdit();self.reference.setFont(theme.mono_font(10));self.reference.setReadOnly(True);self.reference.setPlainText(reference);self.tabs.addTab(self.reference,'Reference DNA')
        if oligo:
            self.oligo=QPlainTextEdit();self.oligo.setFont(theme.mono_font(10));self.oligo.setReadOnly(True);self.oligo.setPlainText(oligo);self.tabs.addTab(self.oligo,'Primer (5′→3′)')
        buttons=QHBoxLayout();copy=QPushButton('Copy Details');copy.clicked.connect(lambda:QApplication.clipboard().setText(self.details.toPlainText()));buttons.addWidget(copy)
        dna=QPushButton('Copy Reference DNA');dna.setEnabled(bool(reference));dna.clicked.connect(lambda:QApplication.clipboard().setText(self.reference_text));buttons.addWidget(dna)
        if oligo:
            ordered=QPushButton('Copy Primer (5′→3′)');ordered.clicked.connect(lambda:QApplication.clipboard().setText(self.oligo_text));buttons.addWidget(ordered)
        buttons.addStretch();close=QPushButton('Close');close.clicked.connect(self.reject);buttons.addWidget(close);layout.addLayout(buttons)

    def _install_binding_browser(self,review):
        self.binding_review=review;self.binding_index=review.selected_index
        import ui.theme as theme
        for editor in [self.details,self.reference]+([self.oligo] if hasattr(self,'oligo') else []):
            editor.setFont(theme.mono_font(10));editor.setStyleSheet(f'QPlainTextEdit {{font-family: "{theme.mono_family()}"; font-size: 10pt;}}')
            editor.setLineWrapMode(QPlainTextEdit.NoWrap)
        row=QHBoxLayout();self.site_previous=QPushButton('‹ Previous Site');self.site_next=QPushButton('Next Site ›')
        self.site_previous.setShortcut('Alt+Left');self.site_next.setShortcut('Alt+Right')
        self.site_previous.setToolTip('Previous binding site (Alt+Left)');self.site_next.setToolTip('Next binding site (Alt+Right)')
        self.site_count=QLabel();self.site_count.setTextFormat(Qt.PlainText)
        row.addWidget(self.site_previous);row.addWidget(self.site_count,1);row.addWidget(self.site_next)
        self.layout().insertLayout(1,row)
        status=QLabel(review.status);status.setTextFormat(Qt.PlainText);status.setWordWrap(True);self.layout().insertWidget(2,status)
        self.site_previous.clicked.connect(lambda:self.show_binding_site(self.binding_index-1))
        self.site_next.clicked.connect(lambda:self.show_binding_site(self.binding_index+1))
        self.show_binding_site(self.binding_index)

    def show_binding_site(self,index):
        review=self.binding_review
        if review.sites and not 0<=index<len(review.sites):return
        from core.primer_binding_review import site_text
        self.binding_index=index
        site=review.sites[index] if 0<=index<len(review.sites) else None
        kind={'3prime':'3′-anchored match','5prime':'5′-only match','recorded':'recorded coordinates'}.get(site.kind,'') if site else ''
        self.site_count.setText(f'Binding site {index+1:,} of {len(review.sites):,} · {kind}' if site else 'No binding sites available')
        self.site_previous.setEnabled(index>0);self.site_next.setEnabled(0<=index<len(review.sites)-1)
        self.details.setPlainText(site_text(review,index));self.reference_text=site.reference if site else '';self.reference.setPlainText(self.reference_text)

    @classmethod
    def for_feature(cls,sequence,feature,parent=None):
        if sequence is None or not any(f is feature for f in sequence.features):raise ValueError('This feature is no longer available in the preview.')
        if not feature.parts and (feature.start>feature.end or feature.end>len(sequence)):
            if not sequence.is_circular:raise ValueError('A wrapped feature requires circular DNA.')
            if feature.end>len(sequence) and not feature.start<feature.end<=feature.start+len(sequence):raise ValueError('A simple feature cannot span multiple complete revolutions.')
            stop=feature.end-len(sequence) if feature.end>len(sequence) else feature.end
            ranges=[(feature.start,len(sequence))]+([(0,stop)] if stop else [])
        else:ranges=[tuple(p) for p in feature.parts] if feature.parts else [(feature.start,feature.end)]
        reference=_reference_segments(sequence,ranges)
        region=', '.join(f'{a+1:,}–{b:,}' for a,b in ranges)
        details=(f'Feature: {feature.name or feature.type}\nType: {feature.type}\nStrand: '+({1:'forward',-1:'reverse'}.get(feature.strand,'unspecified'))+
            f'\nMap visibility: {"shown" if feature.visible else "hidden"}\nColor: {feature.color or "default"}\nReference: {sequence.name or "Untitled DNA"} ({len(sequence):,} bp; {sequence.topology})\nRegions: {region}\nReference segments: {len(reference):,} bases\n\nReference DNA is the top-strand text concatenated in the listed segment order; it is not a translated or reverse-complemented sequence.\n\nNotes:\n{feature.notes}\n\nQualifiers:\n'+'\n'.join(str(key)+': '+str(item) for key,value in feature.qualifiers.items() for item in (value if isinstance(value,(list,tuple)) else [value])))
        return cls('Feature Details — Read Only',details,reference,parent=parent)

    @classmethod
    def for_primer(cls,sequence,primer,site=None,parent=None):
        from core.primer_binding_review import binding_review
        return cls.from_binding_review(binding_review(sequence,primer,site),parent)

    @classmethod
    def from_binding_review(cls,review,parent=None):
        from core.primer_binding_review import site_text
        reference=review.sites[review.selected_index].reference if review.selected_index>=0 else ''
        dialog=cls('Primer Details — Read Only',site_text(review,review.selected_index),reference,review.oligo,parent)
        dialog._install_binding_browser(review)
        return dialog
