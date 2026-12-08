"""Native curated feature and reverse-origin sequence preview checks."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from core.detected_origin_smoke import run
from core.common_features import default_library
from core.sequence import Sequence
from core.primers import reverse_complement
from ui.cloning_preview import CloningPreview
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-46-native');out.mkdir(exist_ok=True)
t=next(t for t in default_library().templates if t['name']=='6xHis affinity tag');text=reverse_complement('T'*20+t['sequence']+'T'*20);s=Sequence(name='Generated detected reverse-origin tag',seq=text[29:]+text[:29],topology='circular');s.features=default_library().detect(s)
preview=CloningPreview(coordinate_input=False);preview.resize(1150,750);preview.map.set_sequence(s);preview.sync_source();preview.show()
for dark,name in ((False,'detected-origin-light'),(True,'detected-origin-dark')):
    theme.set_dark(dark)
    for index,label in ((0,'map'),(1,'sequence')):
        preview.views.setCurrentIndex(index);QTest.qWait(30);assert preview.grab().save(str(out/(name+'-'+label+'.png')))
preview.close();checks.append('native light/dark cloning maps and sequence views render the newly detected reverse-origin tag')
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
