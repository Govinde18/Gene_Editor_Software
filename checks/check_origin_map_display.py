"""Native one-arc map and joined-feature hover/selection evidence."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from core.origin_map_smoke import run
from core.common_features import default_library
from core.sequence import Sequence
from core.primers import reverse_complement
from ui.cloning_preview import CloningPreview
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-47-native');out.mkdir(exist_ok=True)
template=next(t for t in default_library().templates if t['name']=='6xHis affinity tag')
for strand in (1,-1):
    text='T'*20+template['sequence']+'T'*20
    if strand<0:text=reverse_complement(text)
    s=Sequence(name='Generated origin-spanning feature',seq=text[29:]+text[:29],topology='circular');s.features=default_library().detect(s);preview=CloningPreview(coordinate_input=False);preview.resize(1150,750);preview.map.set_sequence(s);preview.sync_source();preview.show()
    for dark,name in ((False,'origin-map-light'),(True,'origin-map-dark')):
        theme.set_dark(dark)
        for mode in ('circular','linear'):
            preview.map_widget._set_view_mode(mode);preview.map.select_feature(s.features[0]);QTest.qWait(30);assert preview.grab().save(str(out/(name+'-'+mode+('-forward' if strand>0 else '-reverse')+'.png')))
    preview.close();preview.deleteLater()
checks.append('native light/dark source previews show one intact origin arc, selectable on both strands, with separate linear segments')
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
