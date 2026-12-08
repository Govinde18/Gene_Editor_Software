"""Native selectable exception amino acids after reversed Gibson donor preparation."""
import os,sys,json,random
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from PySide6.QtCore import Qt,QPointF
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.cloning_panel import CloningPanel
from ui.annotation_inspector import AnnotationInspector
from core.translation_remap_smoke import run
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();parent=QWidget();checks=run(parent);parent.close()
rng=random.Random(4208);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n));c=CoreEngine();c.set_sequence(Sequence(name='Generated vector',seq=dna(400)));raw=dna(160);raw=raw[:34]+'TGA'+raw[37:]
donor=Sequence(name='Generated Sec donor',seq=raw,topology='linear',features=[Feature(name='Annotated Sec CDS',type='CDS',start=30,end=90,qualifiers={'codon_start':'2','transl_except':'(pos:35..37,aa:Sec)'})])
panel=CloningPanel(c);panel.resize(1250,850);panel.show();g=panel._gibson;g._insert.text.setPlainText(donor.seq);g._insert._source_sequence=donor.clone();g._insert.source_changed.emit();g._insert.start.setValue(21);g._insert.end.setValue(150);g._insert.orientation.setCurrentIndex(1)
g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);g._workflow.preview();product=g._workflow._product;assert product is not None,g._result.toPlainText();p=g._workflow.previews[-1];p.views.setCurrentIndex(1);QTest.qWait(50);canvas=p.viewer.canvas()
feature=next(f for f in p.viewer.sequence.features if f.name=='Annotated Sec CDS');key=('cds',id(feature));records,lookup,strand=canvas._protein_records(key);record=next(item for item in records if item[1]=='U');line=record[0]//canvas._bases_per_line;start=line*canvas._bases_per_line
cell=next(item for item in canvas._translation_geometry(start,min(len(product),start+canvas._bases_per_line)) if item[0]==key and item[2]=='U');canvas.ensure_line_rect_visible(line,cell[-1]);QTest.qWait(30)
point=QPointF(cell[-1].center().x()-canvas.horizontalScrollBar().value(),cell[-1].center().y()+canvas.line_view_y(line)).toPoint();assert canvas.viewport().rect().contains(point);QTest.mouseClick(canvas.viewport(),Qt.LeftButton,pos=point)
assert canvas.selected_protein()=='U' and set(pos for a,b in canvas.selected_ranges() for pos in range(a,b))==set(record[2])
out=Path('validation/preview-42-native');out.mkdir(exist_ok=True)
for dark,name in ((False,'verified-exception-codon-light.png'),(True,'verified-exception-codon-dark.png')):
    theme.set_dark(dark);QTest.qWait(30);assert panel.grab().save(str(out/name))
inspector=AnnotationInspector.for_feature(p.viewer.sequence,feature);inspector.resize(1000,750);inspector.show();QTest.qWait(30);assert 'gge_coding_remap' in inspector.details.toPlainText() and 'Verified cloning coordinate transfer' in inspector.details.toPlainText()
assert inspector.grab().save(str(out/'verified-feature-details-dark.png'));inspector.close();panel.close()
checks+=['a remapped Sec residue remains visible and individually selects its exact reverse-strand codon in the Gibson product','read-only feature details retain readable transfer provenance beside the rewritten exception']
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
