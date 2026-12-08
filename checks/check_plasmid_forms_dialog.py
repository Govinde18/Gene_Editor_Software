"""Exercise the actual form editor on generated DNA without touching user files."""
import os,sys,json,copy
from pathlib import Path
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root));os.environ['QT_QPA_PLATFORM']='windows'
import RNA
from PySide6.QtWidgets import QApplication,QCheckBox,QDialogButtonBox
from PySide6.QtCore import QTimer,Qt,QPoint
from PySide6.QtTest import QTest
from tests.test_gel_simulation import fixture
from core.engine import CoreEngine
from ui.gel_workspace import GelWorkspace
from ui import theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();core=CoreEngine();core.set_sequence(fixture());before=copy.deepcopy(core.sequence.to_dict())
w=GelWorkspace(core);w.resize(1180,760);w.show();w.stop();w.mode.setCurrentIndex(w.mode.findData('isolation'));w.stop()
out=root/'validation/plasmid-forms-dialog';out.mkdir(exist_ok=True);errors=[]
def edit():
    dialog=app.activeModalWidget()
    try:
        assert dialog is not None
        boxes=dialog.findChildren(QCheckBox);assert len(boxes)==4
        dimer=next(box for box in boxes if 'dimer' in box.text().lower());assert not dimer.isChecked()
        QTest.mouseClick(dimer,Qt.LeftButton,Qt.NoModifier,QPoint(8,dimer.height()//2));assert dimer.isChecked()
        assert dialog.grab().save(str(out/'forms-editor.png'))
        buttons=dialog.findChild(QDialogButtonBox);QTest.mouseClick(buttons.button(QDialogButtonBox.Ok),Qt.LeftButton)
    except Exception as exc:
        errors.append(repr(exc))
        if dialog:dialog.reject()
try:
    QTimer.singleShot(0,edit);w.edit_forms();assert not errors,errors
    assert w.lane_settings[0]['plasmid_forms']['dimer']['enabled']
    w.calculate()
    for _ in range(1000):
        QTest.qWait(20)
        if w.job.process is None:break
    assert len(w.results[0]['bands'])==4,w.status.text();assert core.sequence.to_dict()==before
    report=dict(passed=True,native_window=True,checks=['actual Plasmid Forms dialog enables optional dimer and commits settings','background calculation renders four selected forms','source DNA and annotations are unchanged'])
except Exception:
    import traceback
    report=dict(passed=False,error=traceback.format_exc())
finally:w.stop();w.close()
(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report));sys.exit(0 if report['passed'] else 1)
