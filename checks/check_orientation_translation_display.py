"""Native orientation preview evidence and selectable remapped exception codons."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from PySide6.QtCore import Qt,QPointF
from core.orientation_translation_smoke import run
from core.sequence_orientation import orient_sequence
from tests.test_orientation_translation import fixture
from ui.sequence_orientation_dialog import SequenceOrientationDialog
from ui.sequence_viewer import SequenceViewer
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-43-native');out.mkdir(exist_ok=True)
source=fixture('origin',-1);dialog=SequenceOrientationDialog(source,'rotate_origin',78);dialog.show();QTest.qWait(30)
assert dialog.apply_button.isEnabled() and 'verified in 1 feature' in dialog.summary.text()
for dark,name in ((False,'orientation-verified-light.png'),(True,'orientation-verified-dark.png')):
    theme.set_dark(dark);QTest.qWait(30);assert dialog.grab().save(str(out/name))
result=dialog.result;dialog.close();viewer=SequenceViewer();viewer.resize(1100,650);viewer.set_sequence(result);viewer.show();QTest.qWait(40);canvas=viewer.canvas();key=('cds',id(viewer.sequence.features[0]));records,lookup,strand=canvas._protein_records(key);record=next(r for r in records if r[1]=='U');line=record[0]//canvas._bases_per_line;start=line*canvas._bases_per_line
cell=next(c for c in canvas._translation_geometry(start,min(len(result),start+canvas._bases_per_line)) if c[0]==key and c[2]=='U');canvas.ensure_line_rect_visible(line,cell[-1]);QTest.qWait(20);point=QPointF(cell[-1].center().x()-canvas.horizontalScrollBar().value(),cell[-1].center().y()+canvas.line_view_y(line)).toPoint();assert canvas.viewport().rect().contains(point);QTest.mouseClick(canvas.viewport(),Qt.LeftButton,pos=point)
assert canvas.selected_protein()=='U' and {p for a,b in canvas.selected_ranges() for p in range(a,b)}==set(record[2]);assert viewer.grab().save(str(out/'oriented-codon-selection-dark.png'));viewer.close()
invalid=fixture();invalid.features[0].qualifiers['transl_except']='(pos:1..1000000000,aa:Sec)';rejected=SequenceOrientationDialog(invalid,'reverse_complement');rejected.show();QTest.qWait(30);assert not rejected.apply_button.isEnabled() and 'transl_except' in rejected.summary.text();assert rejected.grab().save(str(out/'invalid-orientation-disabled-dark.png'));rejected.close()
checks+=['native whole-DNA previews display verified programmed-translation counts and retain Apply for supported origin changes','the oriented Sec residue individually selects its exact codon while an oversized invalid annotation disables Apply']
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
