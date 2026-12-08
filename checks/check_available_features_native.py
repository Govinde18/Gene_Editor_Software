"""Verify available installed references and public-vector annotations locally."""
import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from Bio import SeqIO
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from core.feature_sources import available_library,installed_library_path
from core.engine import CoreEngine
from core.sequence import Sequence
from ui.feature_library_dialog import FeatureLibraryDialog
import ui.theme as theme

path=installed_library_path();assert path is not None
library,report=available_library();assert report['source_features']==1453 and report['loaded_templates']==1445 and not report['skipped'] and len(library.templates)==1530
app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/available-feature-reference-native');out.mkdir(exist_ok=True)
record=SeqIO.read('third_party/common_features/U55762.1.gb','genbank');core=CoreEngine();core.set_sequence(Sequence(name='Public pEGFP-N1 — common-feature coverage',seq=str(record.seq),topology='circular'));before=core.seq_str
dialog=FeatureLibraryDialog(core);dialog.resize(1280,850);dialog.show();started=time.perf_counter();dialog.detect()
for _ in range(1500):
    if dialog.job.process is None:break
    QTest.qWait(20)
elapsed=time.perf_counter()-started
expected={'CMV promoter':(364,568),'Kozak sequence':(672,682),'NeoR/KanR':(2628,3423)}
rows={name:next(i for i,f in enumerate(dialog.results) if f.name==name and (f.start,f.end)==region) for name,region in expected.items()}
assert dialog.matches.item(rows['Kozak sequence'],0).checkState()==Qt.Unchecked
captures=[]
for dark in (False,True):
    theme.set_dark(dark);label='dark' if dark else 'light'
    dialog.tabs.setCurrentIndex(0);dialog.template_filter.setText('CMV');QTest.qWait(120)
    image=out/('available-library-'+label+'.png');assert dialog.grab().save(str(image));captures.append(str(image))
    dialog.tabs.setCurrentIndex(1);dialog.result_filter.clear();dialog.matches.setCurrentCell(rows['Kozak sequence'],1);dialog.show_match(rows['Kozak sequence']);dialog.review_preview.views.setCurrentIndex(1);QTest.qWait(120)
    image=out/('kozak-detection-'+label+'.png');assert dialog.grab().save(str(image));captures.append(str(image))
dialog.uncheck_button.click()
for row in rows.values():dialog.matches.item(row,0).setCheckState(Qt.Checked)
dialog.apply();assert core.seq_str==before and len(core.sequence.features)==3;core.undo();assert core.seq_str==before and not core.sequence.features
dialog.installed.setChecked(False);assert len(dialog.library.templates)==102;dialog.detect()
for _ in range(1000):
    if dialog.job.process is None:break
    QTest.qWait(20)
names={f.name for f in dialog.results};assert {'CMV immediate-early promoter (pEGFP-N1)','Kozak consensus sequence','neomycin phosphotransferase'}<=names
assert core.seq_str==before and not core.sequence.features;dialog.cleanup();dialog.reject();dialog.deleteLater();app.processEvents()
value=dict(passed=True,native_window=True,local_reference=report,combined_templates=1530,independent_templates=102,expected_regions=expected,background_seconds=elapsed,source_unchanged=True,manual_kozak_review=True,single_step_undo=True,captures=captures,scope='No installed reference DNA or feature database is copied into the application or this report')
(out/'report.json').write_text(json.dumps(value,indent=2),encoding='utf-8');print(json.dumps(value))
