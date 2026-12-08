"""Native visual/performance QA for managed synthetic alignment documents."""
import sys,time,tempfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtGui import QTextCursor
from ui.main_window import MainWindow
from core.alignment_io import read_alignment
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();w=MainWindow()
out=Path('validation/preview-0.9.0-7-visual');out.mkdir(exist_ok=True)
data=dict(format='gge-alignment',version=1,name='Synthetic sequence comparison',molecule='DNA',names=['reference','sample','🧬 control'],rows=['ACGT'*225,'AC-T'*225,'ACGT'*225])
a=w._show_alignment(data);a.row.setCurrentIndex(1);a.start.setValue(405);a.end.setValue(415);a.select_range();app.processEvents()
assert a.page.value()==2 and 'ungapped position' in a.status.text()
positions=[]
for line,(row,left,prefix) in a._lines.items():
    if left!=400:continue
    block=a.text.document().findBlockByNumber(line);cursor=QTextCursor(block);cursor.setPosition(block.position()+prefix);positions.append(a.text.cursorRect(cursor).left())
assert max(positions)-min(positions)<=1,positions
theme.set_dark(False);app.processEvents();assert a.grab().save(str(out/'alignment-light.png'))
theme.set_dark(True);app.processEvents();assert a.grab().save(str(out/'alignment-dark.png'))
before=list(a.data['rows']);a.trim();assert len(a.data['rows'][0])==11;a.step(False);assert a.data['rows']==before
assert (a.start.value(),a.end.value())==(405,415)
with tempfile.TemporaryDirectory() as folder:
    a.document.path=str(Path(folder)/'synthetic.ggealign');assert w._save_documents([a]);assert not a.document.dirty
    b=w._show_alignment(read_alignment(a.document.path),a.document.path);assert b.page.value()==2 and b.start.value()==405
    b._close_approved=True;b.close()
    recovery=w.enable_recovery(str(Path(folder)/'recovery'),review=False);assert recovery.write_document(a)
    a._close_approved=True;a.close()
    assert not recovery.write_document(a)
    recovery.finish();w._recovery=None
large=dict(format='gge-alignment',version=1,name='Synthetic paged performance',molecule='DNA',names=['row'+str(i) for i in range(200)],rows=['ACGT'*250 for _ in range(200)])
started=time.perf_counter();c=w._show_alignment(large);app.processEvents();opening=time.perf_counter()-started
started=time.perf_counter();c.page.setValue(3);app.processEvents();paging=time.perf_counter()-started
assert len(c.text.toPlainText())<150000 and opening<10 and paging<5
c._close_approved=True;c.close()
for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
report=dict(passed=True,rows=200,columns=1000,opening_seconds=opening,page_seconds=paging)
(out/'metrics.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
