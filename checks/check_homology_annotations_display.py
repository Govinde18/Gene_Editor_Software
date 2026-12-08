"""Native homology product annotation selection on both strands and the origin."""
import os,sys,json,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from unittest.mock import patch
from core.engine import CoreEngine
from core.primers import reverse_complement
from ui.cloning_panel import CloningPanel
from ui.annotation_inspector import AnnotationInspector
from tests.test_homology_annotations import vector,donor,coding
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();theme.set_dark(False)
out=Path(os.environ.get('GOVINDE_NATIVE_OUTPUT','validation/preview-38-native'));out.mkdir(exist_ok=True)
c=CoreEngine();c.set_sequence(vector());before=copy.deepcopy(c.sequence.to_dict());panel=CloningPanel(c);panel.resize(1250,850);panel.show();g=panel._gibson
source=donor();g._insert.text.setPlainText(source.seq);g._insert.name.setText(source.name);g._insert._source_sequence=source.clone();g._insert.source_changed.emit()
g._insert.start.setValue(21);g._insert.end.setValue(150);g._insert.orientation.setCurrentIndex(1)
g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);g._workflow.preview();app.processEvents()
product=g._workflow._product;assert product is not None,g._result.toPlainText();assert len(product.features)==7 and len(product.primers)==6
p=g._workflow.previews[-1];p.views.setCurrentIndex(2);app.processEvents()
row=next(i for i in range(p.features.rowCount()) if p.features.item(i,0).text()=='Donor reverse joined');p._feature_row(row,0);p.views.setCurrentIndex(1);app.processEvents()
assert p.viewer.get_selected_text()==coding(source,source.features[1]);assert len(p.viewer.get_selected_ranges())==2
assert panel.grab().save(str(out/'gibson-reversed-joined-feature-light.png'))
p.views.setCurrentIndex(3);row=next(i for i in range(p.primers.rowCount()) if p.primers.item(i,0).text()=='Duplicate donor oligo');p._primer_row(row,0);p.views.setCurrentIndex(1);theme.set_dark(True);app.processEvents()
assert p.viewer.get_selected_text()==reverse_complement(source.seq[25:45]);assert panel.grab().save(str(out/'gibson-reversed-primer-dark.png'))
seen=[]
with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.oligo_text) or 0):p._inspect_primer_row(row,0)
assert seen==[source.primers[0].sequence]
p.views.setCurrentIndex(3);row=next(i for i in range(p.primers.rowCount()) if p.primers.item(i,0).text()=='Origin oligo');p._primer_row(row,0);p.views.setCurrentIndex(1);app.processEvents()
assert len(p.viewer.get_selected_ranges())==2;assert p.viewer.get_selected_text()==c.sequence.primers[2].sequence
assert panel.grab().save(str(out/'gibson-retained-origin-primer-dark.png'))
assert c.sequence.to_dict()==before
checks=['Gibson product contains retained vector/donor features and six bound primer records','reversed joined donor feature selects both product segments in its original coding order','reversed donor primer selects the correct reference strand while read-only inspection retains the exact ordered oligo','retained vector primer navigates both sides of the circular origin without modifying the source vector']
panel.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
