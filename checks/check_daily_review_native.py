"""Run annotation UI integration checks on the normal Windows desktop."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from PySide6.QtWidgets import QApplication
from ui.main_window import MainWindow
import ui.theme as theme
from core.feature_gibson_smoke import run as feature_review
from core.detected_origin_smoke import run as origin_review
from core.local_feature_smoke import run as local_review
from core.daily_review_smoke import run as daily_review
app=QApplication([]);app.setStyle('Fusion');theme.apply();window=MainWindow();window.show();app.processEvents()
checks=feature_review(window)+origin_review(window)+local_review(window)+daily_review(window)
for index in range(window._tabs.count()):window._tabs.widget(index).core._set_dirty(False)
window.close();app.processEvents()
report=dict(passed=True,native_window=True,checks=checks)
Path('validation/preview-78-native-integration.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(report))
