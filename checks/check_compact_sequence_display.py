"""Native render and packaged-scenario checks for compact sequence rows."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QWidget
from tests.test_compact_sequence_layout import CompactSequenceLayoutTests
from core.compact_sequence_smoke import run
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-39-native');out.mkdir(exist_ok=True)
test=CompactSequenceLayoutTests();test.app=app
v,c=test.viewer();theme.set_dark(False);app.processEvents()
old=c.n_lines*c._lh;compact=c._line_offsets[-1]
assert v.grab().save(str(out/'compact-dense-sequence-light.png'))
c.scroll_to(270);theme.set_dark(True);app.processEvents()
assert v.grab().save(str(out/'compact-joined-sequence-dark.png'))
v.close();test.doCleanups()
parent=QWidget();checks=run(parent);parent.close()
report=dict(passed=True,checks=checks,fixture_uniform_pixels=old,fixture_compact_pixels=compact,saved_pixels=old-compact,reduction_percent=round(100*(1-compact/old),1))
(out/'compact-results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
