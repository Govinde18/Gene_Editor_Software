"""Native lazy whole-DNA review on generated cut labels."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QTableView,QTableWidget
from ui.sequence_enzyme_review import SequenceEnzymeReview
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-23-native');out.mkdir(exist_ok=True);checks=[]
rows=[(i,f'Alias{i} ({i+1:,})') for i in range(20000)];current=[True];started=time.perf_counter()
d=SequenceEnzymeReview(rows,20000,0,20000,whole_document=True,can_navigate=lambda:current[0]);d.show();app.processEvents();elapsed=time.perf_counter()-started
assert isinstance(d.table,QTableView) and not isinstance(d.table,QTableWidget);assert d.model.rowCount()==20000
assert d.grab().save(str(out/'whole-dna-dark.png'));checks.append('whole-DNA review opens 20,000 cut groups in a lazy table')
d.filter.setText('Alias19999');assert d.model.rowCount()==1 and d.selected_row()==19999
d.copy_selection();assert 'Alias19999 (20,000)' in app.clipboard().text() and 'Alias19998' not in app.clipboard().text()
assert d.grab().save(str(out/'far-coordinate-filter.png'));checks.append('a filtered last cut keeps its original coordinate and selected copy scope')
requested=[];d.cut_requested.connect(requested.append);d.keep_open.setChecked(True);d.navigate();assert requested==[19999] and d.isVisible()
d.filter.setText('Alias1999');d.step(1);d.navigate();assert requested[-1] in range(1999,20000);checks.append('repeated navigation uses original source rows after filtering')
theme.set_dark(False);d.filter.setText('missing');assert not d.go.isEnabled() and d.model.rowCount()==0
assert d.grab().save(str(out/'empty-whole-dna-light.png'));d.filter.clear();current[0]=False;d.navigate();assert not d.go.isEnabled();d.copy_list();assert 'Source changed' in app.clipboard().text();d.reject()
checks.append('empty filters and source changes block navigation while retaining historical copies')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks,initial_open_seconds=round(elapsed,3),fixture='20,000 generated cut groups; one machine, not a universal performance claim'),indent=2));print(json.dumps(dict(checks=checks,initial_open_seconds=elapsed),indent=2))
