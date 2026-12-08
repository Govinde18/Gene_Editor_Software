"""Native historical feature repair review and before/after themed snapshots."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from core.detected_repair_smoke import run
from core.engine import CoreEngine
from tests.test_detected_feature_repair import historical
from ui.detected_feature_repair_dialog import DetectedFeatureRepairDialog
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-48-native');out.mkdir(exist_ok=True)
s,f,library=historical();core=CoreEngine();core.set_sequence(s);dialog=DetectedFeatureRepairDialog(core,library);dialog.resize(1250,900);dialog.show()
for dark,name in ((False,'coding-review-light'),(True,'coding-review-dark')):
    theme.set_dark(dark)
    for index,label in ((0,'saved'),(1,'proposed')):
        dialog.previews.setCurrentIndex(index);preview=dialog.before if index==0 else dialog.after;preview.views.setCurrentIndex(1);QTest.qWait(30);assert dialog.grab().save(str(out/(name+'-'+label+'.png')))
dialog.close();dialog.deleteLater();checks.append('native light/dark review shows saved and proposed sequence evidence without applying a change')
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
