"""Native independent clicks, pair selection and full-protein copying of repeated codons."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from PySide6.QtCore import Qt,QPointF
from core.repeated_translation_smoke import run
from tests.test_repeated_translation_display import source,PROTEIN,CODING
from ui.sequence_viewer import SequenceViewer
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close();out=Path('validation/preview-44-native');out.mkdir(exist_ok=True)
for reverse in (False,True):
    s=source(reverse);viewer=SequenceViewer();viewer.resize(1200,650);viewer.set_sequence(s);viewer.show();QTest.qWait(30);viewer._set_translation_frames(());canvas=viewer.canvas();canvas.set_line_width(60);QTest.qWait(20);key=('cds',id(s.features[0]))
    cells=sorted([c for line in range(canvas.n_lines) for c in canvas._translation_geometry(line*60,min(len(s),(line+1)*60)) if c[0]==key],key=lambda c:c[1]);assert len(cells)==7
    for cell in cells[2:4]:
        line=cell[3][1]//60;canvas.ensure_line_rect_visible(line,cell[-1]);QTest.qWait(10);point=QPointF(cell[-1].center().x()-canvas.horizontalScrollBar().value(),cell[-1].center().y()+canvas.line_view_y(line)).toPoint();QTest.mouseClick(canvas.viewport(),Qt.LeftButton,Qt.ShiftModifier if cell[1]==3 else Qt.NoModifier,pos=point)
    assert canvas.selected_protein()=='GG' and canvas.selected_coding_dna()=='GGGGGG'
    for dark,name in ((False,'repeated-residues-light'),(True,'repeated-residues-dark')):
        theme.set_dark(dark);QTest.qWait(20);assert viewer.grab().save(str(out/(name+('-reverse' if reverse else '-forward')+'.png')))
    canvas.select_translation();assert canvas.selected_protein()==PROTEIN and canvas.selected_coding_dna()==CODING;viewer.close()
checks+=['native forward and reverse repeated-centre residues remain individually clickable and Shift-select as the two-residue protein GG','entire-translation selection retains all seven computed residues and the explicitly repeated coding DNA']
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
