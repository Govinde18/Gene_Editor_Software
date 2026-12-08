"""Native domain-map and residue-selection verification on a generated protein."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QPoint
from PySide6.QtTest import QTest
from core.protein import ProteinRecord,ProteinDocument
from ui.protein_workspace import ProteinWorkspace
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply()
protein=ProteinRecord(name='Synthetic domains',sequence='MKLAVVA'*25,features=[dict(name='Domain A',type='Region',start=10,end=65),dict(name='Domain B',type='Region',start=90,end=150)])
window=ProteinWorkspace(ProteinDocument(protein));window.show();window.tabs.setCurrentWidget(window.feature_page);app.processEvents();QTest.qWait(100)
assert len(window.feature_page.map.boxes)==2
rectangle,index=window.feature_page.map.boxes[0]
QTest.mouseClick(window.feature_page.map,Qt.LeftButton,pos=rectangle.center().toPoint());app.processEvents()
cursor=window.sequence_view.textCursor();assert (cursor.selectionStart(),cursor.selectionEnd())==(10,65)
assert window.tabs.currentWidget() is window.feature_page
window.feature_page.show_sequence(1);cursor=window.sequence_view.textCursor();assert (cursor.selectionStart(),cursor.selectionEnd())==(90,150)
window.tabs.setCurrentWidget(window.feature_page);app.processEvents()
out=Path('validation/preview-9-native');out.mkdir(exist_ok=True);assert window.grab().save(str(out/'protein-domains.png'))
result=dict(passed=True,checks=['native domain-map rendering with two feature lanes','domain click and table navigation select exact residues'])
(out/'protein-domain-results.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2));window._close_approved=True;window.close()
