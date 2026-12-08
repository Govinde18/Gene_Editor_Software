"""Native proposed-feature review on generated source DNA."""
import sys,json,random,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from core.feature_library import FeatureLibrary
from core.engine import CoreEngine
from core.commands import InsertCommand
from ui.feature_library_dialog import FeatureLibraryDialog
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();theme.set_dark(True);out=Path('validation/preview-29-native');out.mkdir(exist_ok=True);checks=[]
A='ACGATTCAGGCTAACGTGCA';B='GCTATAGCGGTACATTCGGA';C='CTGACATGGTGACCTAGTCA'
rng=random.Random(28028);text=list(''.join(rng.choice('ACGT') for _ in range(180)));text[20:40]=A;text[90:110]=reverse_complement(B);text[170:]=C[:10];text[:10]=C[10:];text=''.join(text)
c=CoreEngine();c.set_sequence(Sequence(name='Generated proposed-feature review',seq=text,topology='circular',features=[Feature(name='Existing user label',type='gene',start=20,end=40)]));before=copy.deepcopy(c.sequence.to_dict())
lib=FeatureLibrary([dict(name='Generated alias A',type='gene',sequence=A,notes='Generated fixture only; no experimental construct.'),dict(name='Generated reverse B',type='gene',sequence=B,notes='Generated reverse-strand proposal.'),dict(name='Generated origin C',type='gene',sequence=C,notes='Generated circular-origin proposal.')])
d=FeatureLibraryDialog(c,lib,auto_detect=True);d.show()
for _ in range(200):
    QTest.qWait(50)
    if d.results:break
assert len(d.results)==3,d.status.text()
assert d.review_preview.map.sequence is not c.sequence and c.sequence.to_dict()==before
assert d.grab().save(str(out/'proposal-map-dark.png'));checks.append('native automatic detection shows the selected proposed annotation in an independent dark-theme map')
origin=next(i for i,f in enumerate(d.results) if f.name=='Generated origin C');d.matches.setCurrentCell(origin,1);d.review_preview.views.setCurrentIndex(1);app.processEvents()
assert d.review_preview.viewer.get_selected_text()==C and d.review_preview.viewer.core is None
assert d.grab().save(str(out/'origin-sequence-dark.png'));checks.append('a circular-origin proposal selects both reference segments in the read-only sequence preview')
reverse=next(i for i,f in enumerate(d.results) if f.name=='Generated reverse B');d.matches.setCurrentCell(reverse,1);assert d.review_preview.map.sequence.features[-1].strand==-1
checks.append('row selection switches the preview to the correct reverse-strand proposal without changing source data')
alias=next(i for i,f in enumerate(d.results) if f.name=='Generated alias A');d.matches.setCurrentCell(alias,1);d.review_preview.views.setCurrentIndex(0);theme.set_dark(False);app.processEvents()
assert d.matches.item(alias,0).checkState()==Qt.Unchecked and 'Existing user label' in d.proposal_details.toPlainText();assert c.sequence.to_dict()==before
assert d.grab().save(str(out/'existing-annotation-light.png'));checks.append('light-theme review names existing same-region annotations and starts the additional label unchecked')
d.result_filter.setText('reverse');app.processEvents();assert d.visible_matches()==[reverse] and d.matches.currentRow()==reverse
assert d.review_preview.map.sequence.features[-1].strand==-1;d.step_match(1);assert d.matches.currentRow()==reverse
assert d.grab().save(str(out/'filtered-reverse-light.png'));checks.append('filtering and repeated navigation retain the original reverse-strand match coordinates')
d.result_filter.setText('absent');app.processEvents();assert not d.next_match.isEnabled() and d.review_preview.map.sequence is None and d.apply_button.isEnabled()
assert '2 checked matches hidden' in d.checked_scope.text();assert d.grab().save(str(out/'empty-filter-scope-light.png'));checks.append('empty filtered results clear the preview while making hidden checked additions explicit')
d.result_filter.clear();d.step_match(1);assert d.matches.currentRow()==alias and d.matches.item(alias,0).checkState()==Qt.Unchecked
assert c.sequence.to_dict()==before;checks.append('clearing filters restores matching navigation and preserves the original inclusion decisions without DNA edits')
c.do(InsertCommand(0,'A'));app.processEvents();assert d.review_preview.map.sequence is None and d.review_preview.viewer.sequence is None and not d.apply_button.isEnabled()
assert d.grab().save(str(out/'invalidated-review-light.png'));checks.append('source edits clear both preview views and prevent adding stale coordinates')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2));d.reject()
