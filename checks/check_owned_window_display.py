"""Native first-show bounds for real PCR and saved-assembly review dialogs."""
import os,sys,json,random,copy
from pathlib import Path
from unittest.mock import patch
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from tests.test_window_view_shortcuts import Store
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from core.assembly_junctions import attach_junctions
from ui.main_window import MainWindow
from ui.pcr_window import PCRWindow
from ui.assembly_review import AssemblyReview
from ui import theme
app=QApplication([]);out=root/'validation/owned-window-display';out.mkdir(exist_ok=True);rows=[]
with patch('ui.main_window.QSettings',return_value=Store()):owner=MainWindow()
initial=theme.is_dark();rng=random.Random(69069);dna=''.join(rng.choices('ACGT',k=1000))
source=Sequence(name='Generated window review',seq=dna,topology='circular',primers=[
    Primer(name='Generated forward',sequence=dna[100:120],start=100,end=120),
    Primer(name='Generated reverse',sequence=reverse_complement(dna[600:620]),start=600,end=620,strand=-1)])
attach_junctions(source,[('Vector','Insert',0,'Generated boundary'),('Insert','Vector',500,'Generated boundary')])
core=CoreEngine();core.set_sequence(source);core._set_dirty(False);before=copy.deepcopy(source.to_dict())
try:
    for dark in (False,True):
        theme.set_dark(dark);label='dark' if dark else 'light'
        dialogs=[PCRWindow(core,source.primers[0],source.primers[1],parent=owner),AssemblyReview(core,parent=owner)]
        for dialog in dialogs:
            try:
                dialog.show();app.processEvents();QTest.qWait(100)
                name=type(dialog).__name__+'-'+label;assert dialog.grab().save(str(out/(name+'.png')))
                work=dialog.screen().availableGeometry();frame=dialog.frameGeometry()
                rows.append(dict(name=name,passed=work.contains(frame),frame=frame.getRect(),work=work.getRect(),capture=str((out/(name+'.png')).relative_to(root))))
                assert core.sequence.to_dict()==before
            finally:dialog.reject();dialog.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
finally:
    theme.set_dark(initial);owner.core._set_dirty(False);owner.close();owner.deleteLater();app.processEvents()
report=dict(passed=all(row['passed'] for row in rows),windows=rows,source_unchanged=True)
(out/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report));sys.exit(0 if report['passed'] else 1)
