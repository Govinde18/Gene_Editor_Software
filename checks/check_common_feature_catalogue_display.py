"""Native light/dark review of the common-feature update using reference DNA."""
import sys,json,hashlib
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA  # Load the analysis runtime before Qt on this Python installation.
from Bio.Data import CodonTable
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.common_features import default_library
from core.compatibility import content_fingerprint
from ui.feature_library_dialog import FeatureLibraryDialog
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');out=Path('validation/common-feature-catalogue-native');out.mkdir(exist_ok=True)
library=default_library();t=next(t for t in library.templates if t['name']=='egfp');dna=t['sequence'];table=CodonTable.unambiguous_dna_by_id[1].forward_table
changed=''.join(next((c for c,aa in table.items() if aa==table.get(dna[i:i+3]) and c!=dna[i:i+3]),dna[i:i+3]) for i in range(0,len(dna),3))
red=next(t['sequence'] for t in library.templates if t['name']=='mCherry')
core=CoreEngine();core.set_sequence(Sequence(name='Reference reporters — annotation review',seq='C'*71+changed+'A'*81+red+'C'*103,topology='circular'))
before=content_fingerprint(core.sequence);captures=[]
dialog=FeatureLibraryDialog(core);dialog.resize(1280,820);dialog.show();dialog.detect()
for _ in range(800):
    if dialog.job.process is None:break
    QTest.qWait(25)
assert dialog.results,dialog.status.text()
for dark in (False,True):
    theme.set_dark(dark);name='dark' if dark else 'light'
    dialog.tabs.setCurrentIndex(0);dialog.template_filter.setText('promoter');QTest.qWait(120)
    path=out/('library-'+name+'.png');assert dialog.grab().save(str(path));captures.append(str(path))
    dialog.tabs.setCurrentIndex(1);dialog.result_filter.setText('egfp');dialog.review_preview.views.setCurrentIndex(1);QTest.qWait(120)
    assert 'Exact protein proposal' in dialog.proposal_label.text(),dialog.proposal_label.text()
    assert 'Protein 100%' in dialog.matches.item(dialog.matches.currentRow(),6).text()
    path=out/('protein-review-'+name+'.png');assert dialog.grab().save(str(path));captures.append(str(path))
assert content_fingerprint(core.sequence)==before and not core.sequence.features
dialog.cleanup();dialog.reject();dialog.deleteLater();app.processEvents()
from Bio import SeqIO
record=SeqIO.read(Path('third_party/common_features/L09137.2.gb'),'genbank')
core.set_sequence(Sequence(name='Public pUC19 — alternative definitions',seq=str(record.seq),topology='circular'));before=content_fingerprint(core.sequence)
dialog=FeatureLibraryDialog(core);dialog.resize(1280,820);dialog.show();dialog.detect()
for _ in range(800):
    if dialog.job.process is None:break
    QTest.qWait(25)
assert dialog._alternative_rows,dialog.status.text()
row=next(i for i in dialog._alternative_rows if 'disagree on strand' in dialog._alternative_notes[i]);dialog.matches.setCurrentCell(row,1);dialog.show_match(row)
dialog.review_preview.views.setCurrentIndex(0)
for dark in (False,True):
    theme.set_dark(dark);name='dark' if dark else 'light';QTest.qWait(150)
    path=out/('overlap-review-'+name+'.png');assert dialog.grab().save(str(path));captures.append(str(path))
assert content_fingerprint(core.sequence)==before and not core.sequence.features
dialog.cleanup();dialog.reject();dialog.deleteLater();app.processEvents()
report=dict(passed=True,source_unchanged=True,template_count=len(library.templates),native_window=True,captures=captures,hashes={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in captures})
(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
