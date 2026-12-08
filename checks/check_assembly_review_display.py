"""Native saved assembly review selection, themes and historical guards."""
import sys, json, random, copy
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from cloning.gibson_plan import plan_gibson
from ui.assembly_review import AssemblyReview
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-18-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(18018)
dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
product=plan_gibson(Sequence(name='Synthetic saved junctions',seq=dna(600),topology='circular'),[('Insert',dna(120))],0).product
core=CoreEngine();core.set_sequence(product);before=copy.deepcopy(product.to_dict())
dialog=AssemblyReview(core);dialog.show();QTest.qWait(100)
assert len(dialog.preview.viewer.get_selected_ranges())==2
canvas=dialog.preview.viewer.canvas();line=(len(product)-20)//canvas._bases_per_line
assert canvas.visible_line_range()[0]<=line<canvas.visible_line_range()[1]
assert dialog.grab().save(str(out/'saved-origin-dark.png'))
checks.append('saved origin junction highlights both circular blocks in the read-only preview')
dialog.step(1);dialog.flank.setValue(10);QTest.qWait(100)
assert [tuple(r) for r in dialog.preview.viewer.get_selected_ranges()]==[(110,130)]
theme.set_dark(False);app.processEvents();assert dialog.grab().save(str(out/'saved-internal-light.png'))
checks.append('internal selection and adjustable flanks remain readable in both themes')
dialog.copy_evidence();assert 'Product SHA-256' in app.clipboard().text();assert product.to_dict()==before
checks.append('saved evidence copying leaves source annotations and sequence unchanged')
core.sequence.seq='N'+core.seq_str[1:];dialog.navigate();assert not dialog.go.isEnabled()
dialog.copy_evidence();assert 'changed' in app.clipboard().text();assert dialog.snapshot.seq==before['seq']
dialog.reject();assert not dialog.timer.isActive()
checks.append('changed DNA blocks document navigation while preserving historical evidence')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
