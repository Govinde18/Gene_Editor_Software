"""Native Windows visual verification using synthetic documents only."""
import sys,os
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from PySide6.QtCore import QPoint,Qt
from core.sequence import Sequence
from core.features import Feature
from core.commands import InsertCommand
from core.rna import RNARecord
from ui.main_window import MainWindow,NAV_HIST
from ui.gel_workbench import GelWorkbench
from ui.publication_export import export_sequence_pdf,PublicationExportDialog
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-0.9.0-6-visual');out.mkdir(exist_ok=True)
w=MainWindow();w.resize(1350,850);w.show()
w.core.new_sequence('Synthetic linked construct','ACGT'*120,'linear')
w.core.do(InsertCommand(40,'ATG'));w.core.checkpoint_construct('Reviewed synthetic insert')
w.current_tab().set_nav(NAV_HIST);app.processEvents();assert w.grab().save(str(out/'history.png'))
curve=dict(format='gge-gel-calibration',version=1,source='Synthetic QA curve, not a measured experiment',
 conditions=dict(buffer='synthetic',agarose_percent=1,field_v_cm=5,run_minutes=40,gel_length_mm=100),points=[[100,80],[1000,50],[10000,20]])
gel=GelWorkbench([('Synthetic digest',[100,500,1000,3000,10000]),('Synthetic PCR',[500,1000])],w)
gel.canvas.calibration=curve;gel.update_scene();gel.show();app.processEvents();assert gel.grab().save(str(out/'gel.png'));gel.close()
from ui.analysis_job import AnalysisJob
from PySide6.QtCore import QEventLoop,QTimer
job=AnalysisJob(w);loop=QEventLoop();results=[];errors=[]
job.succeeded.connect(lambda value:(results.append(value),loop.quit()));job.failed.connect(lambda value:(errors.append(value),loop.quit()))
QTimer.singleShot(15000,loop.quit);job.start('rna_fold',sequence='GGGAAACCC');loop.exec();job.cancel()
assert results and not errors,errors
rna=w._show_rna(RNARecord(name='Synthetic RNA',sequence='GGGAAACCC'));rna.completed(results[0])
app.processEvents();QTest.mouseClick(rna.canvas,Qt.LeftButton,pos=QPoint(20,rna.canvas.height()-35));assert rna.text.textCursor().selectedText()=='G'
assert rna.grab().save(str(out/'rna.png'));rna._close_approved=True;rna.close()
seq=Sequence(name='Synthetic publication layout',seq='ATGAAACCCTAA'*500,topology='linear',features=[Feature(name='Synthetic CDS',type='CDS',start=0,end=120)])
result=export_sequence_pdf(seq,str(out/'sequence.pdf'));assert result['pages']>1
import fitz
pdf=fitz.open(out/'sequence.pdf');pdf[0].get_pixmap(matrix=fitz.Matrix(1.3,1.3)).save(str(out/'sequence-page1.png'))
assert '5941' in ''.join(p.get_text() for p in pdf);pdf.close()
dialog=PublicationExportDialog(w.current_tab().map.canvas,seq,w);dialog.show();app.processEvents();assert dialog.grab().save(str(out/'export-controls.png'));dialog.close()
w.core._set_dirty(False);w.close()
print('Native graph, calibrated gel, RNA selection, publication controls and multi-page PDF verified.')
