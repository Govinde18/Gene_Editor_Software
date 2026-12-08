"""Native bounded sequence enzyme lanes and complete overflow review."""
import sys,json,random
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPointF
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from restriction.digest import CutSite
from ui.main_window import MainWindow,NAV_SEQ
from ui.sequence_enzyme_review import SequenceEnzymeReview
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-21-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(21021);dna=''.join(rng.choice('ACGT') for _ in range(240));source=Sequence(name='Generated sequence-label demo',seq=dna,topology='circular',features=[Feature(name='Synthetic feature',start=0,end=120)],primers=[Primer(name='Prepared primer',sequence=dna[20:40],start=20,end=40)])
window=MainWindow();window.resize(1250,790);window.core.set_sequence(source);window.core._set_dirty(False);window.show();window.current_tab().set_nav(NAV_SEQ);c=window.current_viewer().canvas();c.set_line_width(60);QTest.qWait(100)
sites=[CutSite('Synthetic enzyme '+str(i)+' with alias',i,i,i+4,1) for i in range(55)];c.set_enzyme_sites(sites);QTest.qWait(50)
geometry=list(c._enzyme_geometry(0));rects=[g[3] for g in geometry if g[0]=='enzyme']
assert c._enzyme_label_overflow[0] and max(row for labels in c._enzyme_label_layout.values() for _,_,row in labels)<=5
assert not any(a.intersects(b) for i,a in enumerate(rects) for b in rects[i+1:]);assert window.grab().save(str(out/'dense-sequence-dark.png'));checks.append('dense sequence labels use bounded font-spaced rows without overlapping each other or clipping past the DNA line')
def inspect(dialog):
    dialog.show();QTest.qWait(40);assert dialog.table.rowCount()==55;assert dialog.grab().save(str(out/'complete-overflow-list.png'))
    dialog.copy_list();assert 'Synthetic enzyme 54' in app.clipboard().text();dialog.table.selectRow(25);dialog.navigate();return 0
badge=next(g for g in geometry if g[0]=='enzyme_overflow');point=badge[3].center().toPoint()
with patch.object(SequenceEnzymeReview,'exec',new=inspect):QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=point)
assert c.caret()==25 and not window.core.dirty;checks.append('overflow badge opens a complete read-only cut list with copy and exact selected-cut navigation')
c.set_enzyme_sites([CutSite('Cross-line enzyme',55,58,62,1)]);QTest.qWait(30)
point=QPointF(c._x_for_index(2),c.line_geometry(1).top_offset+c._ch+3+c.line_view_y(1)).toPoint();QTest.mouseClick(c.viewport(),Qt.LeftButton,pos=point)
assert c.caret()==62;checks.append('a bottom-strand cut on the following sequence line remains visible and navigable')
theme.set_dark(False);window.core.set_sequence(Sequence(name='Generated terminal-cut demo',seq=dna[:120],topology='linear'));window.core._set_dirty(False);c.set_enzyme_sites([CutSite('Terminal enzyme',115,120,120,1)]);QTest.qWait(40)
assert 'after 120' in list(c._enzyme_geometry(1))[0][2];assert window.grab().save(str(out/'terminal-cut-light.png'));checks.append('linear terminal cuts remain labelled after the last base and render in light mode')
window.core._set_dirty(False);window.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
