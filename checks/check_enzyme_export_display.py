"""Generated source cut exports in both application themes."""
import sys,json,csv
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.enzyme_review_export import source_identity
from ui.sequence_enzyme_review import SequenceEnzymeReview
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-24-native');out.mkdir(exist_ok=True);checks=[]
source=Sequence(name='Generated source — export review',seq='ACGT'*5000,topology='linear')
current=[True]
d=SequenceEnzymeReview([(i,f'Generated{i} ({i+1:,})') for i in range(20000)],20000,0,20000,whole_document=True,source_info=source_identity(source),can_navigate=lambda:current[0]);d.show();app.processEvents()
assert d.export_button.isEnabled() and d.table.viewport().height()>200 and d.source_label.text().startswith(source.name)
assert d.grab().save(str(out/'export-dark.png'));checks.append('20,000-row review exposes source identity and export controls without obscuring the table')
d.filter.setText('Generated19999');d.export_scope.setCurrentIndex(1);target=out/'matching.tsv'
with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',return_value=(str(target),'')):d.export_review()
with target.open(encoding='utf-8',newline='') as f:rows=list(csv.DictReader(f,delimiter='\t'))
assert len(rows)==1 and rows[0]['cut_boundary_0based']=='19999' and rows[0]['reference_sha256']==source_identity(source)['sha256']
assert d.grab().save(str(out/'matching-export-dark.png'));checks.append('matching scope exports the original far-cut boundary and snapshot hash')
theme.set_dark(False);current[0]=False;d.export_scope.setCurrentIndex(2)
with patch('ui.sequence_enzyme_review.QFileDialog.getSaveFileName',return_value=(str(target),'')):d.export_review()
assert not d.go.isEnabled() and d.export_button.isEnabled();assert d.grab().save(str(out/'historical-export-light.png'));checks.append('light-theme historical export remains available while stale navigation is disabled')
d.filter.setText('absent');assert not d.export_button.isEnabled();d.export_scope.setCurrentIndex(0);assert d.export_button.isEnabled()
assert d.grab().save(str(out/'empty-filter-light.png'));checks.append('empty matching scope disables export while all-snapshot scope remains explicit')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2));d.close()
