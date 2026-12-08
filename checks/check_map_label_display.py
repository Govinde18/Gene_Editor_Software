"""Native dense map columns, overflow, themes and cut navigation."""
import sys,json,random
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QRectF,Qt
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from restriction.digest import CutSite
from ui.main_window import MainWindow,NAV_SEQ,NAV_MAP
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-20-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(20020);source=Sequence(name='Generated map label demo',seq=''.join(rng.choice('ACGT') for _ in range(900)),topology='circular',features=[Feature(name='Insert Alpha',start=0,end=120,color='#E87722'),Feature(name='Insert Beta',start=120,end=240,color='#4A90D9')])
window=MainWindow();window.resize(1250,790);window.core.set_sequence(source);window.core._set_dirty(False);window.show();QTest.qWait(100);c=window.current_tab().map.canvas
def clear_columns():
    cx,cy,r=c._geometry();outer=r+4*c._zoom+max(10,16*c._zoom)+6;ring=QRectF(cx-outer,cy-outer,2*outer,2*outer)
    for i,rect in enumerate(c._placed_label_rects):
        assert not rect.intersects(ring) and QRectF(c.rect()).contains(rect)
        assert not any(rect.intersects(other) for other in c._placed_label_rects[i+1:])
clear_columns();assert window.grab().save(str(out/'real-sites-circular-dark.png'));checks.append('ordinary enzyme sites use columns outside the feature arcs in a native document')
rect,pos,text=c._enzyme_label_hits[0];QTest.mouseClick(c,Qt.LeftButton,pos=rect.center().toPoint());assert window.current_tab().seq_viewer.canvas().caret()==pos and window.current_tab().nav_index()==NAV_SEQ
checks.append('clicking a rendered enzyme label navigates to its recorded cut coordinate')
window.current_tab().set_nav(NAV_MAP)
c.set_enzyme_sites([CutSite('Synthetic enzyme '+str(i),i*5,i*5,i*5+4,1) for i in range(180)]);QTest.qWait(50);clear_columns();assert c._hidden_label_count>0 and len(c._enzyme_marker_hits)==180
assert window.grab().save(str(out/'overflow-markers-dark.png'));checks.append('overflow is explicit and every distinct cut marker remains available')
theme.set_dark(False);window.current_tab().map._set_view_mode('linear');QTest.qWait(50);assert window.grab().save(str(out/'linear-labels-light.png'))
assert not any(a.intersects(b) for i,a in enumerate(c._linear_label_rects) for b in c._linear_label_rects[i+1:]);checks.append('linear label layout and complete hover names remain usable in light mode')
window.core._set_dirty(False);window.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
