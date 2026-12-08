"""Native-window visual checks using synthetic PCR and alignment fixtures."""
import sys,json,random,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.engine import CoreEngine
from core.primers import reverse_complement
from ui.pcr_window import PCRWindow
from ui.alignment_workspace import AlignmentWorkspace
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-12-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(12012);dna=''.join(rng.choice('ACGT') for _ in range(240));dna=dna[:80]+dna[20:40]+dna[100:]
core=CoreEngine();core.set_sequence(Sequence(name='Synthetic repeated-site template',seq=dna));w=PCRWindow(core);w.resize(1180,850);w.show()
w._fwd_seq.setText('AAAAAA'+dna[20:40]);w._rev_seq.setText(reverse_complement(dna[160:180]));w._run();started=time.monotonic()
while w._job.process is not None and time.monotonic()-started<25:QTest.qWait(30)
QTest.qWait(200)
assert w.result is None and len(w._plans)==2;assert w.grab().save(str(out/'pcr-choose-sites.png'));checks.append('multiple PCR products await explicit site-pair choice')
w._products.setCurrentIndex(1);QTest.qWait(150);assert w.result.amplicon=='AAAAAA'+dna[80:180];assert w.grab().save(str(out/'pcr-selected-product.png'));checks.append('selected tailed product and native binding-site diagram')
w._min_match.setValue(15);assert w.result is None and not w._seq_view.toPlainText();w.reject();checks.append('changed primer settings clear prior prediction')
a=AlignmentWorkspace(dict(format='gge-alignment',version=1,name='Synthetic alignment reflow',molecule='DNA',names=['Forward read','Reverse read'],rows=['ACGT'*250,'ACGT'*250]));a.resize(1150,750);a.show();a.width_choice.setCurrentText('Fit width');a.start.setValue(43);a.end.setValue(49);a.select_range();QTest.qWait(250)
wide=a._block_width;assert a.text.textCursor().selectedText()=='GTACGTA';assert a.grab().save(str(out/'alignment-wide.png'))
a.resize(820,750);QTest.qWait(250);assert a._block_width<wide;assert a.text.textCursor().selectedText()=='GTACGTA';assert a.grab().save(str(out/'alignment-narrow.png'));checks.append('alignment resize changes block width and retains exact selected columns')
a._close_approved=True;a.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
