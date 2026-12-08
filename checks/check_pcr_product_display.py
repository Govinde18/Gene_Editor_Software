"""Native comparison/evidence/ambiguity checks with synthetic PCR input."""
import sys,json,random,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import reverse_complement
from ui.pcr_window import PCRWindow
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-15-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(15015);dna=''.join(rng.choice('ACGT') for _ in range(240));dna=dna[:80]+dna[20:40]+dna[100:];core=CoreEngine();core.set_sequence(Sequence(name='Synthetic PCR product comparison',seq=dna,topology='linear'))
w=PCRWindow(core);w.resize(1220,850);w.show();w._fwd_seq.setText('AAAAAA'+dna[20:40]);w._rev_seq.setText(reverse_complement(dna[160:180]))
def wait():
    started=time.monotonic();ticks=0
    while w._job.process is not None and time.monotonic()-started<25:QTest.qWait(30);ticks+=1
    assert w._job.process is None,w._status.text()
    return ticks
w._run();assert wait()>0;QTest.qWait(100);assert w._product_table.rowCount()==2 and w.result is None;assert w.grab().save(str(out/'product-comparison.png'));checks.append('background search remains responsive and lists explicit product alternatives')
w._product_table.selectRow(1);w._tabs.setCurrentWidget(w._evidence);QTest.qWait(100);assert w.result.f_start==20 and 'AAAAAA' in w._evidence.toPlainText();assert w.grab().save(str(out/'binding-evidence.png'));w._copy_evidence();assert 'Product SHA-256' in app.clipboard().text();checks.append('selected table row synchronizes complete binding evidence and copy')
core.sequence.seq=dna[:115]+'N'+dna[116:];w._run();wait();w._products.setCurrentIndex(1);w._tabs.setCurrentWidget(w._curves);QTest.qWait(100);assert w._curves.melt()==[];assert w.grab().save(str(out/'ambiguous-product-curves.png'));checks.append('ambiguous products show unavailable GC and melt estimates')
w._run();w._cancel_search();QTest.qWait(100);assert w._job.process is None and not w._plans and not w._evidence.toPlainText();w.reject();checks.append('cancellation clears stale products and evidence')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
