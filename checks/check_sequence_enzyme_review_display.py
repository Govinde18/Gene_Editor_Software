"""Native filtered enzyme review with repeated navigation and copy scope."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from ui.sequence_enzyme_review import SequenceEnzymeReview
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-22-native');out.mkdir(exist_ok=True);checks=[]
rows=[(1,'EcoRI (2)'),(10,'BamHI, EcoRI (11)'),(20,'BamHI (21)'),(35,'HindIII (36)')]
state=[True];dialog=SequenceEnzymeReview(rows,80,0,80,can_navigate=lambda:state[0]);dialog.show();app.processEvents();requested=[];dialog.cut_requested.connect(requested.append)
dialog.filter.setText('ecori');dialog.keep_open.setChecked(True);dialog.step(1);dialog.navigate();assert requested==[10] and dialog.isVisible()
assert dialog.grab().save(str(out/'filtered-review-dark.png'));checks.append('name filtering and keep-open navigation leave the selected cut review visible')
dialog.copy_selection();assert 'BamHI, EcoRI (11)' in app.clipboard().text() and 'HindIII' not in app.clipboard().text();dialog.copy_list();assert 'HindIII (36)' in app.clipboard().text()
checks.append('selected copy is scoped to one row while Copy All retains hidden cut groups')
theme.set_dark(False);dialog.filter.setText('absent');assert not dialog.go.isEnabled() and not dialog.copy_selected.isEnabled() and dialog.copy_all.isEnabled()
assert dialog.grab().save(str(out/'empty-filter-light.png'));dialog.filter.clear();assert dialog.go.isEnabled();checks.append('empty search results disable row actions and recover on clearing the filter in light mode')
state[0]=False;dialog.navigate();assert not dialog.go.isEnabled() and requested==[10];dialog.copy_list();assert 'Source changed' in app.clipboard().text();dialog.reject();checks.append('source changes block repeated navigation while preserving explicitly historical copies')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
