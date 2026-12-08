"""Native primer-focus scenarios plus a settled duplicate-record preview render."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from tests.test_primer_reveal import PrimerRevealTests
from core.primer_reveal_smoke import run
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close()
out=Path('validation/preview-41-native');out.mkdir(exist_ok=True);test=PrimerRevealTests();test.app=app
preview,source=test.preview();preview._primer_row(next(i for i in range(preview.primers.rowCount()) if preview._primer_record(i) is source.primers[0]),0);preview.views.setCurrentIndex(1);QTest.qWait(50);test.wait_for_labels(preview.viewer.canvas())
for dark,name in ((False,'primer-focus-light.png'),(True,'primer-focus-dark.png')):
    theme.set_dark(dark);QTest.qWait(30);test.wait_for_labels(preview.viewer.canvas());assert preview.grab().save(str(out/name))
test.doCleanups();report=dict(passed=True,checks=checks);(out/'primer-focus-results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
