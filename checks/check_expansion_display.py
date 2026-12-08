"""Native Windows UI/worker checks using only generated fixtures."""
import sys,json,random,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QMessageBox
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from ui.main_window import MainWindow,NAV_SEQ
from ui.msa_dialog import MSADialog
from ui.contig_dialog import ContigDialog
from ui.crispr_dialog import CRISPRDialog
from ui.document_overview import DocumentOverview
import ui.theme as theme

app=QApplication([]);app.setOrganizationName('Govinde QA');app.setApplicationName('Expansion Visual Check');app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-9-native');out.mkdir(exist_ok=True);checks=[]
w=MainWindow();w.resize(1400,900);w.move(50,50);w.show()
rng=random.Random(571);ref=''.join(rng.choice('ACGT') for _ in range(360));w.core.new_sequence('Synthetic expanded workflow',ref,'circular')
w.core.add_feature(Feature(name='Synthetic CDS',type='CDS',start=30,end=210));tab=w.current_tab();tab.set_nav(NAV_SEQ);tab.set_split_view(True);app.processEvents();QTest.qWait(200)
assert w.grab().save(str(out/'combined-map-sequence.png'));checks.append('native combined map and sequence layout')

def wait(job,seconds=35):
    started=time.monotonic()
    while job.process is not None and time.monotonic()-started<seconds:QTest.qWait(50)
    assert job.process is None,'worker did not complete'

msa=MSADialog(w);msa.molecule.setCurrentText('protein');msa.input.setPlainText('>reference\nMKLAVVA\n>sample1\nMKLVVA\n>sample2\nMRLAVVA');msa.show();msa.run();wait(msa.job)
assert msa.result is not None,msa.status.text();assert msa._advanced_result['molecule']=='protein';msa.grab().save(str(out/'muscle-protein.png'));checks.append('MUSCLE protein calculation through the native UI worker')
msa.engine.setCurrentText('MAFFT');msa.molecule.setCurrentText('RNA');msa.input.setPlainText('>reference\nACGUCAGUACGU\n>sample1\nACGUCGUACGU\n>sample2\nACGUCAGUUCGU');msa.run();wait(msa.job)
assert msa.result is not None,msa.status.text();assert msa._advanced_result['molecule']=='RNA';checks.append('MAFFT RNA calculation through the native UI worker');msa.close()
contigs=ContigDialog(w);contigs.input.setPlainText('>left\n'+ref[:200]+'\n>right\n'+ref[120:]);contigs.show();contigs.run();wait(contigs.job);assert contigs.result is not None,contigs.status.text();assert contigs.result['contigs'][0]['consensus']==ref;contigs.grab().save(str(out/'read-assembly.png'));checks.append('native read-assembly preview and consensus');contigs.close()
crispr=CRISPRDialog(w.core,w);crispr.show();crispr.run();wait(crispr.job);assert crispr.result is not None,crispr.status.text();assert crispr.table.rowCount()>0;crispr.grab().save(str(out/'crispr-review.png'));checks.append('native local CRISPR guide review');crispr.close()
overview=DocumentOverview(w);overview.show();overview.detect();wait(overview.job);assert overview.results is not None,overview.status.text();overview.grab().save(str(out/'document-overview.png'));checks.append('native document metadata and background bulk detection');overview.close()
from core.protein import ProteinRecord
p=w._show_protein(ProteinRecord(name='Synthetic domains',sequence='MKLAVVA'*25,features=[dict(name='Domain A',type='Region',start=10,end=65),dict(name='Domain B',type='Region',start=90,end=150)]));p.tabs.setCurrentWidget(p.feature_page);app.processEvents();assert len(p.feature_page.map.boxes)==2;p.grab().save(str(out/'protein-domains.png'));p._close_approved=True;p.close();checks.append('native protein domain map')
from core.chromatogram import load_chromatogram
t=w._show_trace(record=load_chromatogram('tests/fixtures/310.ab1'));t.canvas.goto(90);t.call.setCurrentText('N');t.correct();app.processEvents();t.grab().save(str(out/'trace-editing.png'));assert t.dirty;t._close_approved=True;t.close();checks.append('native editable trace inspection with original ABI fixture')
from ui.analysis_job import AnalysisJob
import psutil
job=AnalysisJob(w);sequence=''.join(rng.choice('ACGT') for _ in range(10000));job.start('advanced_msa',names=['r'+str(i) for i in range(6)],sequences=[sequence[:5000]+rng.choice('ACGT')+sequence[5001:] for _ in range(6)],engine='MUSCLE')
QTest.qWait(1000);owned=[(p.pid,p.create_time()) for p in psutil.Process().children(recursive=True) if p.name().lower()=='muscle.exe'];assert owned,'No MUSCLE child was observed before cancellation';job.cancel();QTest.qWait(500)
for pid,created in owned:
    assert not psutil.pid_exists(pid) or psutil.Process(pid).create_time()!=created,'MUSCLE child survived cancellation'
checks.append('cancelling the UI worker terminates its MUSCLE child job')
for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
