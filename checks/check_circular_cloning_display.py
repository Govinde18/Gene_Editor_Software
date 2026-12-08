"""Native circular donor selections and read-only product primer navigation."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtTest import QTest
from PySide6.QtCore import QRectF
from core.engine import CoreEngine
from core.primers import reverse_complement
from ui.cloning_panel import CloningPanel
from tests.test_circular_cloning_regions import circular_donor
from tests.test_homology_annotations import vector,binding
from core.circular_cloning_smoke import run
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path(os.environ.get('GOVINDE_CIRCULAR_OUTPUT','validation/preview-40-native'));out.mkdir(exist_ok=True)
c=CoreEngine();c.set_sequence(vector());panel=CloningPanel(c);panel.resize(1250,850);panel.show();g=panel._gibson;source=circular_donor()
g._insert.text.setPlainText(source.seq);g._insert.name.setText(source.name);g._insert._source_sequence=source.clone();g._insert.source_changed.emit();g._insert.start.setValue(351);g._insert.end.setValue(60)
g._workflow.tabs.setCurrentIndex(1);preview=g._workflow.previews[1];preview.views.setCurrentIndex(1);theme.set_dark(False);app.processEvents()
assert preview.viewer.get_selected_ranges()==[(350,400),(0,60)]
assert preview.viewer.get_selected_text()==source.seq[350:]+source.seq[:60]
assert panel.grab().save(str(out/'circular-donor-selection-light.png'))
g._insert.orientation.setCurrentIndex(1);g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);g._workflow.preview();product=g._workflow._product;assert product is not None
preview=g._workflow.previews[-1];preview.views.setCurrentIndex(3);row=next(i for i in range(preview.primers.rowCount()) if preview.primers.item(i,0).text()=='Forward origin oligo');preview._primer_row(row,0);preview.views.setCurrentIndex(1);theme.set_dark(True);QTest.qWait(50)
assert preview.viewer.get_selected_text()==reverse_complement(binding(source,source.primers[0]))
if os.environ.get('GOVINDE_REQUIRE_PRIMER_FOCUS')=='1':
    canvas=preview.viewer.canvas()
    for _ in range(100):
        QTest.qWait(10)
        site=canvas._active_primer_site
        labels=[] if site is None else [label.translated(-canvas.horizontalScrollBar().value(),canvas.line_view_y(site[0]//canvas._bases_per_line)) for p,arrow,label,text in canvas._primer_geometry(site[0]//canvas._bases_per_line) if canvas._primer_is_active(p)]
        if labels and all(QRectF(canvas.viewport().rect()).contains(label) for label in labels):break
    else:raise AssertionError('The selected product primer start label is not visible')
assert panel.grab().save(str(out/'reversed-origin-product-primer-dark.png'))
panel.close();parent=QWidget();checks=run(parent);parent.close();checks+=['native circular donor preview highlights both sides of the origin without selecting the intervening DNA','reversed assembled donor primer selects the reverse-complemented reference interval in the dark product preview']
report=dict(passed=True,checks=checks);(out/'results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
