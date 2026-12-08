"""Native read-only feature and primer inspector views on generated DNA."""
import sys,json,copy
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.cloning_preview import CloningPreview
from ui.annotation_inspector import AnnotationInspector
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();theme.set_dark(True);out=Path('validation/preview-30-native');out.mkdir(exist_ok=True);checks=[]
f=Feature(name='Generated origin feature',type='gene',start=0,end=120,parts=[[108,120],[0,8]],notes='Generated UI fixture only.',qualifiers={'citation':'Generated reference','note':['Joined across the origin']})
s=Sequence(name='Generated inspector demo',seq='ACGT'*30,topology='circular',features=[f],primers=[Primer(name='Generated primer',sequence='ACGTACGTACGT',start=5,end=17)])
before=copy.deepcopy(s.to_dict());p=CloningPreview(coordinate_input=False);p.resize(950,760);p.map.set_sequence(s);p.sync_source();p.show();app.processEvents();seen=[]
def inspect_feature(d):
    d.show();app.processEvents();assert d.details.isReadOnly() and d.reference.isReadOnly();assert '109–120, 1–8' in d.details.toPlainText()
    assert d.grab().save(str(out/'feature-details-dark.png'));seen.append(d.reference_text);d.reject();return 0
with patch.object(AnnotationInspector,'exec',new=inspect_feature):p.map.feature_double_clicked.emit(f)
assert seen==[s.seq[108:]+s.seq[:8]];checks.append('native map activation opens an immutable dark-theme feature snapshot with circular segments')
seen=[]
with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.details.toPlainText()) or 0):p.features.cellDoubleClicked.emit(0,0)
assert 'Generated origin feature' in seen[0];checks.append('cloning feature-list activation opens the same read-only annotation details')
p.views.setCurrentIndex(1);app.processEvents();theme.set_dark(False);c=p.viewer.canvas();primer=p.viewer.sequence.primers[0];c._active_primer_site=(30,42,-1)
def inspect_primer(d):
    d.show();app.processEvents();assert d.oligo.isReadOnly() and d.oligo_text==primer.sequence and '31–42 (reverse)' in d.details.toPlainText()
    assert d.grab().save(str(out/'primer-details-light.png'));d.reject();return 0
with patch.object(AnnotationInspector,'exec',new=inspect_primer):p.viewer.primer_activated.emit(primer)
checks.append('light-theme primer snapshot separates the displayed reverse binding interval from the primary site')
_,rect=next(c._feature_geometry(0,c._bases_per_line));menu=c._context_menu(rect.center().toPoint());actions={a.text():a for a in menu.actions()}
assert actions['View Feature Details…'].isEnabled() and not actions['Edit Feature…'].isEnabled() and not actions['Delete Feature Annotation'].isEnabled()
p.viewer.toggle_edit_mode();assert not p.viewer.is_edit_mode() and not p.viewer._edit_btn.isChecked();assert s.to_dict()==before
assert p.grab().save(str(out/'read-only-sequence-light.png'));menu.deleteLater();checks.append('read-only preview controls disable annotation mutation and DNA edit mode while preserving source data')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2));p.close()
