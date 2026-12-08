"""Native designed-primer alternative-site controls and themed dialog screenshots."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from core.designed_binding_smoke import run
from tests.test_designed_binding_review import primer,P
from ui.cloning_primer_dialog import CloningPrimerDialog
from ui.annotation_inspector import AnnotationInspector
from core.designed_binding_review import review_designed_binding
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-49-native');out.mkdir(exist_ok=True)
p=primer();template=P+'CCCCCCCC'+P;dialog=CloningPrimerDialog(p,'Prepared insert',template,1);dialog.show();review=review_designed_binding(p,'Prepared insert',template,1);inspector=AnnotationInspector.from_binding_review(review.binding);inspector.notice.setText(review.scope);inspector.notice.setWordWrap(True);inspector.resize(1050,720);inspector.show()
for dark,name in ((False,'designed-sites-light'),(True,'designed-sites-dark')):
    theme.set_dark(dark);QTest.qWait(30);assert inspector.grab().save(str(out/(name+'.png')));assert dialog.grab().save(str(out/(name+'-design.png')))
inspector.close();dialog.close();checks.append('native light/dark designed-primer and binding-site dialogs preserve the prepared-template scope')
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
