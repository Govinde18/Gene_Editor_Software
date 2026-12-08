"""Native generated primer-site selection and linked UI in both themes."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPoint,QPointF,QEvent
from PySide6.QtTest import QTest
from PySide6.QtGui import QMouseEvent
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from ui.main_window import MainWindow,NAV_SEQ,NAV_PRIM
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-25-native');out.mkdir(exist_ok=True);checks=[]
p=Primer(name='Generated repeated primer',sequence='ACGTTGCAAGTC',start=2,end=14)
s=Sequence(name='Generated primer selection demo',seq='GG'+p.sequence+'N'*14+p.sequence+'N'*14+reverse_complement(p.sequence)+'CC',topology='linear',primers=[p],hybridization=dict(enabled=True,min_match=12,min_tm=0))
w=MainWindow();w.resize(1180,820);w.core.set_sequence(s);w.core._set_dirty(False);w.show();theme.set_dark(True);tab=w.current_tab();tab.set_nav(NAV_SEQ);c=tab.seq_viewer.canvas();c.set_line_width(100);app.processEvents()
site=next(p for p in c._display_primers if p.start==28)
_,a,b,row=next(e for e in c._primer_rows[(0,1)] if e[0] is site)
point=QPoint(round((c._x_for_index(a)+c._x_for_index(b-1)+c._cw)/2),round(c.line_geometry(0).top_offset-3-row*c._primer_row_step))
QTest.mouseClick(c.viewport(),Qt.LeftButton,Qt.NoModifier,point);app.processEvents()
assert tab.seq_viewer.get_selected_range()==(28,40) and tab.primer_panel.my_primers._selected() is p and tab.nav_index()==NAV_SEQ
assert w.grab().save(str(out/'alternate-site-dark.png'));checks.append('native alternate-site click selects the displayed DNA and links its source primer row')
hover=QMouseEvent(QEvent.MouseMove,QPointF(point),QPointF(point),Qt.NoButton,Qt.NoButton,Qt.NoModifier)
app.sendEvent(c.viewport(),hover);app.processEvents();assert '29' in c.viewport().toolTip() and '40' in c.viewport().toolTip(),repr(c.viewport().toolTip())
checks.append('hover identifies the displayed binding coordinates rather than the stored primary site')
theme.set_dark(False);tab.set_nav(NAV_PRIM);app.processEvents();assert tab.primer_panel.my_primers._table.currentRow()==0
assert w.grab().save(str(out/'linked-primer-light.png'));checks.append('light-theme primer list retains the linked row after changing views')
tab.set_nav(NAV_SEQ);site=next(p for p in c._display_primers if p.strand==-1);c._select_primer(site,scroll=False);app.processEvents()
assert tab.seq_viewer.get_selected_range()==(54,66) and not w.core.dirty
assert w.grab().save(str(out/'reverse-site-light.png'));checks.append('reverse-site selection remains independent of document DNA and dirty state')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2));w.close()
