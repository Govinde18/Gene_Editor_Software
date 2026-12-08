"""Live binding preview. Search settings are local to this editor."""
from copy import copy
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QWidget, QVBoxLayout, QHBoxLayout, QLabel, QSpinBox, QCheckBox, QPushButton, QApplication
from core.primers import Primer
from core.hybridization import binding_sites
from core.primer_duplex import primer_duplex
from .primer_duplex_view import PrimerDuplexView


class PrimerBindingPreview(QWidget):
    def __init__(self, sequence, primer=None, site=None, parent=None):
        super().__init__(parent)
        self.source = sequence
        self.snapshot = copy(sequence)
        self.snapshot.seq = str(sequence.seq)
        self.initial = copy(primer) if primer is not None else None
        self.initial_site = site
        self.oligo = ''
        self.sites = []
        self.index = -1
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self.refresh)
        layout = QVBoxLayout(self); layout.setContentsMargins(0, 6, 0, 0)
        controls = QHBoxLayout()
        controls.addWidget(QLabel('Minimum 3′ match:'))
        self.minimum = QSpinBox(); self.minimum.setRange(8, 100)
        self.minimum.setValue(max(8, min(100, int(sequence.hybridization.get('min_match', 12)))))
        controls.addWidget(self.minimum)
        self.mismatch = QCheckBox('Allow one isolated mismatch')
        self.mismatch.setChecked(bool(sequence.hybridization.get('allow_mismatch', False)))
        controls.addWidget(self.mismatch); controls.addStretch()
        layout.addLayout(controls)
        self.status = QLabel(); self.status.setWordWrap(True); layout.addWidget(self.status)
        self.view = PrimerDuplexView(); layout.addWidget(self.view)
        navigation = QHBoxLayout()
        self.previous = QPushButton('Previous Site'); self.next = QPushButton('Next Site')
        navigation.addWidget(self.previous); navigation.addWidget(self.next); navigation.addStretch()
        self.copy_selection=QPushButton('Copy Selected Bases');self.copy_selection.setEnabled(False)
        self.copy_selection.setToolTip('Copy selected primer bases in ordered 5′→3′ direction, including any selected tail bases.')
        self.copy_selection.clicked.connect(lambda:QApplication.clipboard().setText(self.view.selected_text()) if self.view.selected_text() else None)
        navigation.addWidget(self.copy_selection)
        layout.addLayout(navigation)
        self.selection_status=QLabel();self.selection_status.setProperty('role','dim');layout.addWidget(self.selection_status)
        self.view.selection_changed.connect(self._selection_changed)
        legend = QLabel('Green: matching · Red, raised: unpaired / mismatch · Amber: ambiguous\nPreview searches both strands without a Tm filter. Automatic document tracks still follow Show Primers → Hybridization Options; these preview controls do not change those settings.')
        legend.setWordWrap(True); legend.setProperty('role', 'dim'); layout.addWidget(legend)
        self.minimum.valueChanged.connect(lambda _: self.schedule(self.oligo))
        self.mismatch.toggled.connect(lambda _: self.schedule(self.oligo))
        self.previous.clicked.connect(lambda: self.show_site(self.index - 1))
        self.next.clicked.connect(lambda: self.show_site(self.index + 1))

    def _selection_changed(self,text):
        self.copy_selection.setEnabled(bool(text))
        self.selection_status.setText(f'{len(text):,} primer bases selected · ordered 5′→3′' if text else '')

    def source_current(self):
        return self.source.seq == self.snapshot.seq and self.source.topology == self.snapshot.topology

    def schedule(self, oligo):
        self.oligo = ''.join(oligo.upper().split())
        self.sites = []; self.index = -1; self.view.set_bases(())
        self.previous.setEnabled(False); self.next.setEnabled(False)
        self.status.setText('Updating binding preview…')
        self._timer.start(140)

    def refresh(self):
        self._timer.stop()
        self.sites = []; self.index = -1
        status = ''
        if not self.source_current():
            status = 'Template changed. Close and reopen this editor before saving.'
        elif not 8 <= len(self.oligo) <= 500 or set(self.oligo) - set('ACGTNRYSWKMBDHV'):
            status = 'Enter a valid primer of 8–500 bases.'
        else:
            try:
                hits = binding_sites(self.snapshot.seq, self.oligo, self.snapshot.is_circular,
                                     self.minimum.value(), None, self.mismatch.isChecked())
                self.sites = [(a, b, strand, True) for a, b, strand, *_ in hits]
            except ValueError as exc:
                status = str(exc)
            # A recorded site remains inspectable, but is never called a prediction.
            if self.initial is not None and self.oligo == self.initial.sequence.upper():
                recorded = self.initial_site or (self.initial.start, self.initial.end, self.initial.strand)
                if not any(x[:3] == recorded for x in self.sites):
                    p = copy(self.initial); p.start, p.end, p.strand = recorded
                    try:primer_duplex(self.snapshot, p)
                    except ValueError:pass
                    else:self.sites.insert(0, (*recorded, False))
                self.index = next((i for i, x in enumerate(self.sites) if x[:3] == recorded), -1)
            if not self.sites and not status:
                status = ('Ambiguous-base binding prediction is unavailable; primer can be saved unbound.'
                          if set(self.oligo) - set('ACGT') else
                          'No site meets these criteria. Primer can be saved unbound; try a shorter minimum match.')
        if self.sites:self.show_site(max(0, self.index))
        else:
            self.view.set_bases(())
            self.status.setText(status)
            self.previous.setEnabled(False); self.next.setEnabled(False)

    def show_site(self, index):
        if not 0 <= index < len(self.sites):return
        self.index = index
        start, end, strand, predicted = self.sites[index]
        p = Primer(sequence=self.oligo, start=start, end=end, strand=strand)
        bases = primer_duplex(self.snapshot, p)
        self.view.set_bases(bases)
        counts = {state: sum(b.state == state for b in bases) for state in ('match', 'mismatch', 'unpaired', 'ambiguous')}
        self.status.setText(f"Site {index + 1} of {len(self.sites)} · {start + 1:,}–{end:,} ({'forward' if strand == 1 else 'reverse'})"
                            + (' · across origin' if end > len(self.snapshot) else '')
                            + (' · predicted' if predicted else ' · recorded coordinates, outside current prediction criteria')
                            + f"\n{counts['match']} matching · {counts['mismatch']} mismatched · {counts['unpaired']} unpaired · {counts['ambiguous']} ambiguous")
        self.previous.setEnabled(index > 0); self.next.setEnabled(index + 1 < len(self.sites))

    def selected_site(self):
        self.refresh() if self._timer.isActive() else None
        return self.sites[self.index][:3] if 0 <= self.index < len(self.sites) else None
