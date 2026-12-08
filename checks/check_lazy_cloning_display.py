"""Native source selection, lazy workspace and annotated map review."""
import os,sys,json,random
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QComboBox
from unittest.mock import patch
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.main_window import MainWindow,NAV_CLONE
from core.lazy_cloning_smoke import run
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();theme.set_dark(False)
out=Path('validation/preview-36-native');out.mkdir(exist_ok=True)
w=MainWindow();w.resize(1240,820);w.show();theme.set_dark(False);app.processEvents()
checks=run(w)
rng=random.Random(36036);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
vector=Sequence(name='Generated annotated vector',seq=dna(450),topology='circular',features=[Feature(name='Backbone marker',start=20,end=180,type='CDS',strand=1)])
tab=w.new_tab(sequence=vector);tab.set_nav(NAV_CLONE);g=tab.cloning_panel._gibson
donor_dna=dna(180);donor=Sequence(name='Generated annotated insert',seq=donor_dna,features=[Feature(name='Insert marker',start=15,end=150,type='CDS',strand=1)],primers=[Primer(name='Insert forward',sequence=donor_dna[5:25],start=5,end=25)])
donor_tab=w.new_tab(sequence=donor)
with patch.object(QComboBox,'showPopup'):g._insert.sources.showPopup()
index=next(i for i in range(g._insert.sources.count()) if g._insert.sources.itemData(i) is donor)
g._insert._choose_source(index);w._tabs.setCurrentWidget(tab);g._workflow.preview();app.processEvents()
assert g._workflow.previews[1].features.rowCount()==1 and g._workflow.previews[1].primers.rowCount()==1
assert w.grab().save(str(out/'annotated-gibson-light.png'))
checks.append('native Gibson workspace displays imported donor features and primers immediately')
theme.set_dark(True);g._workflow.tabs.setCurrentIndex(1);app.processEvents()
assert w.grab().save(str(out/'annotated-donor-dark.png'))
checks.append('annotated donor workspace renders in dark mode without constructing unrelated cloning families')
assert len(tab.cloning_panel._methods.created())==1
for i in range(w._tabs.count()):
    core=getattr(w._tabs.widget(i),'core',None)
    if core:core._set_dirty(False)
w.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
