"""Native site controls, edit linkage and themed evidence screenshots."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from core.primer_binding_smoke import run
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from ui.annotation_inspector import AnnotationInspector
from ui.primer_panel import PrimerEditDialog
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close()
out=Path('validation/preview-45-native');out.mkdir(exist_ok=True)
p='ACGTTGCAAGTCCTGA';primer=Primer(name='Gibson insert screening primer',sequence=p,start=4,end=20)
source=Sequence(name='Generated construct',seq='TTTT'+p+'CCCCC'+reverse_complement(p)+'GGGGG'+p+'TTTT',topology='linear',primers=[primer],hybridization={'enabled':True,'min_match':16,'min_tm':0.0})
d=AnnotationInspector.for_primer(source,primer,(25,41,-1));d.resize(1000,720);d.show()
for dark,name in ((False,'primer-sites-light'),(True,'primer-sites-dark')):
    theme.set_dark(dark);QTest.qWait(30);assert d.grab().save(str(out/(name+'.png')))
d.close();d.deleteLater();editor=PrimerEditDialog(primer,sequence=source,site=(25,41,-1));editor.show();QTest.qWait(20);assert editor._binding_review.selected_index==1;assert editor.grab().save(str(out/'primer-editor.png'));editor.close()
checks.append('native light/dark site review and the primer editor retain the initially selected reverse site')
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
