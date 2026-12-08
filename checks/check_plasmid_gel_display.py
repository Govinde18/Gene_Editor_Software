"""Native Windows gel rendering and actual background-process integration."""
import os,sys,json
from pathlib import Path
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
os.environ['QT_QPA_PLATFORM']='windows'
import RNA
from PySide6.QtWidgets import QApplication
from core.gel_workspace_smoke import run
from ui import theme
app=QApplication([]);app.setStyle('Fusion');theme.apply()
out=root/'validation/plasmid-gel-native';out.mkdir(exist_ok=True);captures=[]
def capture(widget,name):
    app.processEvents();path=out/(name+('-dark' if theme.is_dark() else '-light')+'.png');assert widget.grab().save(str(path));captures.append(str(path.relative_to(root)))
checks=[]
try:
    for dark in (False,True):
        theme.set_dark(dark);checks.extend(run(capture=capture))
    from ui.main_window import MainWindow,NAV_GEL
    from core.sequence import Sequence
    from unittest.mock import patch
    from tests.test_window_view_shortcuts import Store
    with patch('ui.main_window.QSettings',return_value=Store()):main=MainWindow()
    main.resize(1280,760);main.core.set_sequence(Sequence(name='Generated main-window gel',seq='ACGT'*700,topology='linear'))
    main.show();main.current_tab().set_nav(NAV_GEL);app.processEvents()
    panel=main.current_tab().gel_panel;assert panel.workspace is not None
    panel.workspace.stop();assert panel.workspaces.currentIndex()==0
    capture(main,'gel-main-window');checks.append('main Gel tab opens the source-aware workspace with legacy comparison retained')
    main.core._set_dirty(False);main.close();main.deleteLater();app.processEvents()
    report=dict(passed=True,native_window=True,checks=checks,captures=captures)
except Exception:
    import traceback
    report=dict(passed=False,error=traceback.format_exc(),checks=checks,captures=captures)
(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report));sys.exit(0 if report['passed'] else 1)

