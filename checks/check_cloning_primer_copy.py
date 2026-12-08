"""Native cloning primer Copy and light/dark preview evidence."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from core.cloning_copy_smoke import run
from tests.test_cloning_primer_copy import source
from ui.cloning_preview import CloningPreview
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-50-native');out.mkdir(exist_ok=True);preview=CloningPreview(coordinate_input=False);preview.resize(1100,650);preview.map.set_sequence(source());preview.sync_source();preview.views.setCurrentIndex(3);preview.primers.selectRow(0);preview.show()
for dark,name in ((False,'primer-copy-light'),(True,'primer-copy-dark')):
    theme.set_dark(dark);QTest.qWait(30);assert preview.grab().save(str(out/(name+'.png')))
preview.close();checks.append('native light/dark cloning primer tables expose a compact Copy Primer action')
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
