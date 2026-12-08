"""Reproducible multi-document palette/navigation workload; no user preferences."""
import os,sys,json,time,random,argparse
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]));os.environ['QT_QPA_PLATFORM']='windows'
from PySide6.QtWidgets import QApplication
from unittest.mock import patch
from ui import theme
from ui.main_window import MainWindow,NAV_ENZ
from core.sequence import Sequence
from core.features import Feature
import shiboken6

class Store:
    def __init__(self):self.values={}
    def value(self,key,default=None,type=None):
        value=self.values.get(key,default);return type(value) if type else value
    def setValue(self,key,value):self.values[key]=value

parser=argparse.ArgumentParser();parser.add_argument('--report',required=True);args=parser.parse_args()
app=QApplication([]);app.setStyle('Fusion');theme.apply()
with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
rng=random.Random(69069)
for i in range(3):
    seq=Sequence(name=f'Generated theme workload {i}',seq=''.join(rng.choices('ACGT',k=12000)),
        features=[Feature(name=f'Generated {j}',start=j*120,end=j*120+80) for j in range(80)])
    tab=window.new_tab(sequence=seq);tab.restriction_panel.select_set('All enzymes');tab.core._set_dirty(False)
tab=window.current_tab();tab.set_nav(NAV_ENZ);window.resize(1300,850);window.show();app.processEvents()
table=tab.restriction_panel._table;table.selectRow(100);old_item=table.item(100,1)
start=time.perf_counter();theme.set_dark(theme.is_dark());app.processEvents();elapsed=round((time.perf_counter()-start)*1000,3)
same=dict(tabs=window._tabs.count(),enzyme_rows=table.rowCount(),same_theme_ms=elapsed,current_row_after=table.currentRow(),previous_current_row=100,item_still_valid=shiboken6.isValid(old_item),subscribers=len(theme._subscribers))
start=time.perf_counter();theme.toggle();app.processEvents();changed=round((time.perf_counter()-start)*1000,3)
result=dict(passed=shiboken6.isValid(old_item) and table.currentRow()==100,same_theme=same,
            real_theme_ms=changed,real_theme_current_row=table.currentRow(),real_theme_item_retained=shiboken6.isValid(old_item),
            scope='Generated 4-tab/3x12000-base/722-enzyme-row workload on this computer; not an across-hardware or SnapGene timing benchmark.')
Path(args.report).write_text(json.dumps(result,indent=2));print(result)
for i in range(window._tabs.count()):window._tabs.widget(i).core._set_dirty(False)
window.close();window.deleteLater();app.processEvents()
sys.exit(0 if result['passed'] else 1)
