"""Native Golden Gate imported annotations and closing-primer navigation."""
import os,sys,json,random,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from unittest.mock import patch
from PySide6.QtWidgets import QApplication
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.golden_gate_annotation_smoke import run
from ui.cloning_panel import GoldenGateTab
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-37-native');out.mkdir(exist_ok=True)
g=GoldenGateTab();g.resize(1250,850);g.show();theme.set_dark(False);app.processEvents()
def dna(seed,n):
    rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
sources=[]
for name,text in [('Generated A','AATG'+dna(11,70)+'GCTT'),('Generated B','GCTT'+dna(12,85)+'AATG')]:
    sources.append(Sequence(name=name,seq=text,topology='linear',features=[Feature(name=name+' coding region',type='CDS',start=10,end=55)],primers=[Primer(name=name+' terminal primer',sequence=text[-20:],start=len(text)-20,end=len(text))]))
before=copy.deepcopy([s.to_dict() for s in sources])
with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=(['A.gge','B.gge'],'')),patch.object(CoreEngine,'parse_file',side_effect=sources):g._load_files()
preview=g._workflow.previews[0];preview.views.setCurrentIndex(1);app.processEvents();preview.viewer.canvas().select_range(10,25)
record=preview.map.sequence;g._table.setCurrentCell(1,2);g._table.item(1,2).setText('GCTT')
assert preview.map.sequence is record and preview.viewer.get_selected_range()==(10,25)
preview.views.setCurrentIndex(2);app.processEvents()
assert preview.features.rowCount()==1 and preview.primers.rowCount()==1
assert g.grab().save(str(out/'golden-gate-source-features-light.png'))
g._input_mode.setCurrentIndex(1);g._terminal_overhangs.setChecked(True)
for row,(left,right) in enumerate([('AATG','GCTT'),('GCTT','AATG')]):g._table.item(row,2).setText(left);g._table.item(row,3).setText(right)
g._workflow.preview();product=g._workflow._product;assert product is not None,g._result.toPlainText()
product_preview=g._workflow.previews[-1];product_preview.views.setCurrentIndex(3);app.processEvents()
row=next(r for r in range(product_preview.primers.rowCount()) if product_preview.primers.item(r,0).text()==sources[1].primers[0].name)
product_preview._primer_row(row,0);product_preview.views.setCurrentIndex(1);app.processEvents()
assert product_preview.viewer.get_selected_text()==sources[1].primers[0].sequence
assert len(product_preview.viewer.get_selected_ranges())==2
assert g.grab().save(str(out/'golden-gate-closing-primer-light.png'))
theme.set_dark(True);product_preview.views.setCurrentIndex(2);app.processEvents()
assert product_preview.features.rowCount()==4 and product_preview.primers.rowCount()==2
assert g.grab().save(str(out/'golden-gate-product-features-dark.png'))
assert [s.to_dict() for s in sources]==before
checks=['Golden Gate imports display source features and primers immediately in native light mode','editing fusion ends and navigating columns preserve the inspected source bases','terminal-reuse product primers navigate both sides of the circular closing overhang and copy/select the intact binding DNA','product feature and primer tables retain annotations in native dark mode without changing original sources']
g.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
