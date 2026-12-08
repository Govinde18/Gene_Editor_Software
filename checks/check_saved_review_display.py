"""Native saved-review presentation checks using synthetic annotated DNA."""
import sys,json,random,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.engine import CoreEngine
from core.primers import Primer,reverse_complement
from core.primer_database import preview_library_annotation
from ui.saved_primer_review import SavedPrimerReview
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-14-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(14014);dna=''.join(rng.choice('ACGT') for _ in range(240));core=CoreEngine();core.set_sequence(Sequence(name='Synthetic saved primer evidence',seq=dna,topology='circular'))
entries=[dict(name='Forward tail',sequence='TTTTTT'+dna[20:44]),dict(name='Reverse tail',sequence='AAAAAA'+reverse_complement(dna[100:124])),dict(name='Origin tail',sequence='CCCCCC'+dna[230:]+dna[:14])]
result=preview_library_annotation(core.sequence,entries,mode='hybridization');review=dict(version=1,**{k:result[k] for k in ('reference_sha256','length','circular','options','sites')})
for site in review['sites']:site['checked']=True
core.sequence.file_metadata['primer_library_review']=review;core.sequence.primers=[Primer.from_dict(s['primer']) for s in review['sites']];before=copy.deepcopy(core.sequence.to_dict());w=SavedPrimerReview(core);w.show();w.table.selectRow(2);QTest.qWait(200)
assert w.go.isEnabled();assert 'across origin' in w.details.toPlainText();assert w.grab().save(str(out/'matching-reference.png'));checks.append('saved origin evidence shows matching reference and annotation presence')
core.sequence.seq='N'+dna[1:];QTest.qWait(500);assert not w.go.isEnabled();assert w.grab().save(str(out/'changed-reference.png'));positions=[];w.position_requested.connect(positions.append);w.navigate();assert not positions;checks.append('live stale-reference warning blocks historical-coordinate navigation')
core.sequence.seq=dna;core.sequence.primers=[];QTest.qWait(500);assert w.go.isEnabled();assert '0/3' in w.status.text();w.copy_evidence();assert 'currently present: no' in app.clipboard().text();assert w.grab().save(str(out/'missing-annotations.png'));checks.append('missing primers are reported without treating matching DNA as changed')
core.sequence.primers=[Primer.from_dict(s['primer']) for s in review['sites']];w.refresh_status();assert core.sequence.to_dict()==before;w.reject();assert not w.timer.isActive();checks.append('viewer leaves DNA and review metadata unchanged and stops idle refresh on close')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
