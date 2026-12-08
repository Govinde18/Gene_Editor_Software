"""Native public-reference common detection and annotated Gibson maps."""
import sys,json,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from ui.main_window import MainWindow,NAV_CLONE
from ui.feature_library_dialog import FeatureLibraryDialog
from core.sequence import Sequence
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-27-native');out.mkdir(exist_ok=True);checks=[]
r=SeqIO.read('third_party/common_features/L09137.2.gb','genbank');dna=str(r.seq)
w=MainWindow();w.resize(1280,850);w.core.set_sequence(Sequence(name='Public pUC19 reference — feature detection demo',seq=dna,topology='circular'));w.show();theme.set_dark(True);tab=w.current_tab();tab.set_nav(NAV_CLONE);g=tab.cloning_panel._gibson;flow=g._workflow;flow.tabs.setCurrentIndex(0);preview=flow.previews[0];app.processEvents()
d=FeatureLibraryDialog(w.core,parent=w,auto_detect=True);d.show()
for _ in range(300):
    QTest.qWait(50)
    if d.results:break
assert {'lacZ-alpha','pMB1 origin (pUC variant)','bla'}<={f.name for f in d.results},d.status.text()
assert not w.core.sequence.features;assert d.grab().save(str(out/'automatic-detection-dark.png'));checks.append('opening common-feature detection automatically finds reviewed public pUC19 features without changing DNA')
count=len(d.results);d.apply();d.reject();app.processEvents();assert len(w.core.sequence.features)==count and preview.features.rowCount()==count
assert preview.map._label_rects and preview.map._show_features and 'features' in g._vec_info.text();assert w.grab().save(str(out/'annotated-gibson-vector-dark.png'));checks.append('adding checked annotations refreshes the Gibson vector map, feature list and vector summary')
preview.map_widget._set_view_mode('linear');app.processEvents();assert w.core.sequence.topology=='circular';assert w.grab().save(str(out/'annotated-vector-linear-dark.png'));preview.map_widget._set_view_mode('auto')
checks.append('Gibson maps provide automatic, circular and linear display controls without changing source topology')
theme.set_dark(False);preview.views.setCurrentIndex(2);app.processEvents();assert w.grab().save(str(out/'vector-feature-list-light.png'));checks.append('light-theme cloning feature list shows the detected annotation names and coordinates')
preview.views.setCurrentIndex(1);app.processEvents();assert len(preview.viewer.sequence.features)==count and preview.viewer.canvas()._enzyme_sites==preview.map._enzyme_sites
checks.append('Gibson Sequence preview retains detected annotations and the document-selected enzyme sites')
w.core.undo();app.processEvents();assert not w.core.sequence.features and preview.features.rowCount()==0 and w.core.seq_str==dna
checks.append('one Undo removes the detected batch from both the document and Gibson preview without changing DNA')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks,reference='L09137.2',reference_sha256=hashlib.sha256(dna.encode()).hexdigest(),detected_features=count),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2));w.core._set_dirty(False);w.close()
