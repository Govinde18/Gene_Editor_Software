"""Generated native PCR template, inline primer and product review captures."""
import os,sys,json,copy,time
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from tests.test_pcr_workspace import fixture
from core.engine import CoreEngine
from ui.pcr_window import PCRWindow
from ui import theme
app=QApplication([]);out=root/'validation/pcr-workspace-native';out.mkdir(exist_ok=True);captures=[];original=theme.is_dark()
for dark in (False,True):
    theme.set_dark(dark);label='dark' if dark else 'light';core=CoreEngine();core.set_sequence(fixture());before=copy.deepcopy(core.sequence.to_dict());window=PCRWindow(core,region=[(100,500)]);window.resize(1180,740);window.show();window.activateWindow();app.processEvents();workspace=window._workspace
    try:
        workspace.primer_combos[0].setCurrentIndex(1);workspace.primer_combos[1].setCurrentIndex(2);workspace.calculate.click();started=time.monotonic()
        while window._job.process is not None and time.monotonic()-started<25:QTest.qWait(40)
        assert window.result is not None,window._status.text()
        def capture(name):
            app.processEvents();QTest.qWait(80);path=out/f'{name}-{label}.png';assert window.grab().save(str(path));captures.append(str(path.relative_to(root)))
        capture('template-map');workspace.source.views.setCurrentIndex(1);capture('template-sequence')
        workspace.tabs.setCurrentIndex(1);workspace.product.views.setCurrentIndex(1);capture('product-sequence')
        assert core.sequence.to_dict()==before and not core.dirty
    finally:window.reject();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(original);(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,source_unchanged=True),indent=2));print('PCR workspace: six native captures, source unchanged')
