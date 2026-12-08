"""Measure generated document construction, not rendering or reaction performance."""
import os,sys,json,time,statistics,argparse
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtCore import QCoreApplication,QEvent
from ui.main_window import MainWindow
from core.sequence import Sequence
from core.release import VERSION
parser=argparse.ArgumentParser();parser.add_argument('--report',required=True);args=parser.parse_args()
app=QApplication([]);started=time.perf_counter();w=MainWindow();cold=time.perf_counter()-started
records=[]
for i in range(3):
 started=time.perf_counter();tab=w.new_tab(sequence=Sequence(name=f'Generated timing {i+1}',seq='ACGT'*250,topology='linear'));seconds=time.perf_counter()-started
 records.append(dict(seconds=round(seconds,4),widgets=len(tab.findChildren(QWidget)),cloning_constructed=getattr(tab,'_cloning_panel',None) is not None or 'cloning_panel' in vars(tab)))
for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
report=dict(version=VERSION,cold_window_seconds=round(cold,4),documents=records,median_document_seconds=statistics.median(r['seconds'] for r in records),limits='Own generated documents; construction only, excluding import time, completed background analysis and painting. Timing varies with machine load; widget counts provide the deterministic comparison.')
Path(args.report).write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
