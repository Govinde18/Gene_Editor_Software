"""Native visual inspection of library review using generated DNA only."""
import sys,json,random,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import reverse_complement
from ui.primer_site_review import PrimerSiteReview
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-13-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(13013);dna=''.join(rng.choice('ACGT') for _ in range(240));core=CoreEngine();core.set_sequence(Sequence(name='Synthetic cloning-primer review',seq=dna,topology='circular'))
mutated=dna[30:45]+('A' if dna[45]!='A' else 'C')+dna[46:54]
entries=[dict(name='Tailed forward',sequence='TTTTTT'+dna[20:44]),dict(name='Tailed reverse',sequence='AAAAAA'+reverse_complement(dna[100:124])),dict(name='Across origin',sequence='CCCCCC'+dna[230:]+dna[:14]),dict(name='Internal mismatch',sequence='TTTTTT'+mutated)]
w=PrimerSiteReview(core,entries);w.mode.setCurrentIndex(1);w.mismatch.setChecked(True);w.show();w.run();start=time.monotonic()
while w.job.process is not None and time.monotonic()-start<25:QTest.qWait(30)
assert w.result is not None,w.status.text();assert w.table.rowCount()>=4;assert not w.add.isEnabled();QTest.qWait(150);assert w.grab().save(str(out/'tailed-primer-review.png'));checks.append('native background review lists both strands, origin and unchecked tailed sites')
row=next(i for i,s in enumerate(w.result['sites']) if s['primer']['name']=='Internal mismatch' and s['primer']['start']==30);w.table.selectRow(row);QTest.qWait(150);assert '22' in w.details.toPlainText() and '^' in w.details.toPlainText();assert w.grab().save(str(out/'mismatch-evidence.png'));checks.append('ordered-oligo mismatch positions and oriented reference comparison are visible')
row=next(i for i,s in enumerate(w.result['sites']) if s['primer']['name']=='Across origin');positions=[];w.position_requested.connect(positions.append);w.table.selectRow(row);w.show_site();assert positions[0].end==254;checks.append('origin-spanning primer navigation uses annealed coordinates')
w.filter_tm.setChecked(True);assert w.result is None and not w.add.isEnabled();assert not core.sequence.primers;w.reject();checks.append('criteria changes clear evidence without modifying DNA')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
