"""Native document entry point and filtered assembly review navigation."""
import sys,json,random
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.assembly_junctions import attach_junctions
from core.commands import ReplaceCommand
from ui.main_window import MainWindow,NAV_SEQ
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-19-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(19019);sequence=Sequence(name='Synthetic assembly navigation',seq=''.join(rng.choice('ACGT') for _ in range(900)),topology='circular',features=[Feature(name='Insert Alpha',start=0,end=120,color='#E87722'),Feature(name='Insert Beta',start=120,end=240,color='#4A90D9')])
attach_junctions(sequence,[('Vector','Insert Alpha',0,'Left convention'),('Insert Alpha','Insert Beta',120,'Internal convention'),('Insert Beta','Vector',240,'Right convention')])
window=MainWindow();window.resize(1250,790);window.core.set_sequence(sequence);window.core._set_dirty(False);window.show();QTest.qWait(100)
tab=window.current_tab();button=tab._junction_button;assert button.isVisible() and button.isEnabled() and button.text()=='Junctions (3)'
assert button.geometry().right()<=button.parentWidget().width();assert window.grab().save(str(out/'document-junction-button.png'))
button.click();dialog=window._assembly_review_dialog;QTest.qWait(100);assert dialog.isVisible()
checks.append('document navigation exposes a fitting Junctions button and opens its saved review')
dialog.filter.setText('insert beta');dialog.step(1);assert dialog.visible_rows()==[1,2] and dialog.table.currentRow()==2
dialog.flank.setValue(10);dialog.navigate();assert tab.nav_index()==NAV_SEQ
assert [tuple(r) for r in tab.seq_viewer.get_selected_ranges()]==[(230,250)]
assert dialog.grab().save(str(out/'filtered-junctions-dark.png'));checks.append('filtered rows cycle correctly and select the declared context in the original document')
theme.set_dark(False);dialog.filter.setText('missing');assert not dialog.copy.isEnabled() and not dialog.go.isEnabled()
assert dialog.preview.viewer.get_selected_ranges()==[];assert dialog.grab().save(str(out/'empty-filter-light.png'))
dialog.filter.clear();assert dialog.table.currentRow()==0 and dialog.go.isEnabled();checks.append('empty results clear hidden DNA selections and recover when the filter is cleared in light mode')
tab.core.do(ReplaceCommand(20,21,'N'));assert not button.isEnabled();dialog.refresh_status();assert not dialog.go.isEnabled()
tab.core.undo();assert button.isEnabled();dialog.reject();tab.core._set_dirty(False);window.close()
checks.append('editing disables stale review entry and undo restores the original coordinate-backed product')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
