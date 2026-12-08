"""Native daily review screenshots and reference-load timings, with public DNA."""
import sys,json,time,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from Bio import SeqIO
from PySide6.QtWidgets import QApplication,QWidget,QTabWidget
from PySide6.QtTest import QTest
from PySide6.QtCore import QPoint
from core.engine import CoreEngine
from core.sequence import Sequence
from core.feature_sources import available_library
from ui.feature_library_dialog import FeatureLibraryDialog
from ui.document_overview import DocumentOverview
from ui.window_geometry import fit_to_screen
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/daily-review-native');out.mkdir(exist_ok=True);captures=[];timings=[]
for _ in range(3):
    start=time.perf_counter();library,reference=available_library();timings.append(time.perf_counter()-start)
record=SeqIO.read('third_party/common_features/U55762.1.gb','genbank');core=CoreEngine();core.set_sequence(Sequence(name='Public pEGFP-N1',seq=str(record.seq),topology='circular'));before=copy.deepcopy(core.sequence.to_dict())
d=FeatureLibraryDialog(core);d.resize(1060,660);d.show();fit_to_screen(d);d.detect()
for _ in range(1000):
    if d.job.process is None:break
    QTest.qWait(20)
assert d.results,d.status.text();row=next(i for i,f in enumerate(d.results) if f.name=='CMV promoter');d.matches.setCurrentCell(row,1);d.show_match(row)
def capture(widget,name):
    app.processEvents();QTest.qWait(100);path=out/(name+'.png');assert widget.grab().save(str(path));captures.append(str(path))
for dark in (False,True):
    theme.set_dark(dark);name='dark' if dark else 'light';capture(d,'compact-feature-review-'+name)
    assert d.review_preview.height()>180
    available=d.screen().availableGeometry();footer=d.apply_button.mapToGlobal(QPoint(0,d.apply_button.height()))
    assert available.contains(footer),(available,footer)
d.options_button.setChecked(True);d.full_descriptions.setChecked(True);d.resize(1120,780);fit_to_screen(d);capture(d,'feature-options-dark')
assert core.sequence.to_dict()==before;d.reject();d.deleteLater();app.processEvents()
class Window(QWidget):
    def __init__(self):super().__init__();self._tabs=QTabWidget(self)
    def add(self,accession,name):
        record=SeqIO.read('third_party/common_features/'+accession+'.gb','genbank');tab=QWidget();tab.core=CoreEngine();tab.core.set_sequence(Sequence(name=name,seq=str(record.seq),topology='circular'));self._tabs.addTab(tab,name);return tab
w=Window();a=w.add('U55762.1','pEGFP-N1');b=w.add('L09137.2','pUC19');before=[copy.deepcopy(t.core.sequence.to_dict()) for t in (a,b)]
bulk=DocumentOverview(w);bulk.resize(1120,740);bulk.show();fit_to_screen(bulk);bulk.detect()
for _ in range(1500):
    if bulk.job.process is None:break
    QTest.qWait(20)
assert bulk.results,bulk.status.text();bulk.result_filter.setText('pEGFP-N1');bulk.check_visible(True);bulk.result_filter.setText('pUC19');assert 'hidden' in bulk.checked_scope.text()
for dark in (False,True):
    theme.set_dark(dark);capture(bulk,'multi-document-review-'+('dark' if dark else 'light'))
assert [t.core.sequence.to_dict() for t in (a,b)]==before
bulk.close_button.click();assert bulk.job.process is None;bulk.deleteLater();w.deleteLater();app.processEvents()
report=dict(passed=True,native_window=True,source_unchanged=True,templates=len(library.templates),cold_reference_seconds=timings[0],warm_reference_seconds=timings[1:],captures=captures,scope='Compact/full review, available libraries, multi-document filters and checked hidden scope; no annotations applied or user files changed')
(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
