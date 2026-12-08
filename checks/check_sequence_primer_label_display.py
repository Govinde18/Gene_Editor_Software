"""Native font-aware primer labels on generated DNA, with enzyme tracks."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPointF,QEvent
from PySide6.QtGui import QMouseEvent
from PySide6.QtTest import QTest
from core.primers import Primer
from core.sequence import Sequence
from restriction.digest import CutSite
from ui.sequence_viewer import SequenceViewer
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-26-native');out.mkdir(exist_ok=True);checks=[]
labels=[Primer(name='Generated primer '+str(i)+' alias '*35,sequence='ACGTACGT',start=2+i*6,end=10+i*6,strand=1 if i<4 else -1) for i in range(8)]
s=Sequence(name='Generated dense primer labels',seq='ACGT'*30,topology='linear',primers=labels);before=copy.deepcopy(s.to_dict())
v=SequenceViewer();v.resize(1100,900);v.set_sequence(s);v.canvas().set_line_width(60);v.show();theme.set_dark(True);c=v.canvas();c.set_enzyme_sites([CutSite('Generated enzyme '+str(i),i,i,i+4,1) for i in range(12)]);app.processEvents()
geometry=list(c._primer_geometry(0));assert len(geometry)==8
for i,(_,arrow,label,text) in enumerate(geometry):
    assert label.left()>=c._left and label.right()<=c._x_for_index(59)+c._cw and '…' in text
    assert not any(label.intersects(other[2]) for other in geometry[i+1:])
assert v.grab().save(str(out/'dense-primer-labels-dark.png'));checks.append('dark-theme dense primer and enzyme tracks retain bounded nonoverlapping primer labels')
p,arrow,label,text=geometry[-1];point=label.center().toPoint();QTest.mouseClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point)
assert v.get_selected_range()==(p.start,p.end);hover=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(point),Qt.NoButton,Qt.NoButton,Qt.NoModifier);app.sendEvent(c.viewport(),hover)
assert p.name in c.viewport().toolTip();checks.append('elided reverse-primer labels select the correct DNA and retain full hover names')
theme.set_dark(False);assert v.grab().save(str(out/'selected-primer-light.png'));assert c._primer_is_active(p);checks.append('light-theme rendering preserves the clicked primer-site selection')
c._label_font=theme.ui_font(15);c._layout_enzyme_labels();c._recompute_line_height();c._cache.clear();c._update_scrollbars();app.processEvents()
geometry=list(c._primer_geometry(0))
assert not any(a[2].intersects(b[2]) for i,a in enumerate(geometry) for b in geometry[i+1:]);assert s.to_dict()==before
assert v.grab().save(str(out/'large-font-light.png'));checks.append('larger label fonts retain separate rows without changing source DNA')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2));v.close()
