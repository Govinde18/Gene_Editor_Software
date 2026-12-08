"""Native review of independent defaults, neutral file labels and public RNA UI."""
import sys,os,json
from pathlib import Path
from unittest.mock import patch
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root));os.environ['QT_QPA_PLATFORM']='windows'
import RNA
from PySide6.QtWidgets import QApplication,QMessageBox,QPushButton
from PySide6.QtCore import QTimer
from core.engine import CoreEngine
from core.sequence import Sequence
from core.rna import RNARecord
from ui.feature_library_dialog import FeatureLibraryDialog
from ui.rna_workspace import RNAWorkspace
from ui.main_window import MainWindow,FILE_FILTER,SAVE_FILTER
from tests.test_window_view_shortcuts import Store
from core.domain_primer_smoke import run as protein_checks
from ui import theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();out=root/'validation/public-release-native';out.mkdir(exist_ok=True);captures=[];checks=[]
def capture(widget,name):
    app.processEvents();p=out/(name+'.png');assert widget.grab().save(str(p));captures.append(str(p.relative_to(root)))
with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
window.show();window.core.set_sequence(Sequence(name='Generated public review',seq='GCCACCATGG'+'ACGT'*300,topology='linear'))
try:
    d=FeatureLibraryDialog(window.core,parent=window);d.show();app.processEvents()
    assert len(d.library.templates)==102 and d.local_report is None and not hasattr(d,'installed')
    capture(d,'independent-feature-library');d.reject();d.deleteLater();checks.append('feature review uses 102 independent templates without installed-library controls')
    assert 'DNA document (*.dna)' in FILE_FILTER and 'DNA document (*.dna)' in SAVE_FILTER
    errors=[]
    def about():
        box=app.activeModalWidget()
        try:assert isinstance(box,QMessageBox) and 'not affiliated' in box.text();capture(box,'independent-about')
        except Exception as exc:errors.append(repr(exc))
        finally:
            if box:box.accept()
    QTimer.singleShot(0,about);window._show_about();assert not errors,errors;checks.append('About identifies independent branding and compatibility without endorsement claims')
    with patch('core.distribution_profile.public_build',return_value=True):rna=RNAWorkspace(RNARecord(sequence='GGGAAACCC'),window)
    rna.show();app.processEvents();button=next(b for b in rna.findChildren(QPushButton) if b.text()=='Predict Structure');assert not button.isEnabled()
    capture(rna,'public-rna-view');rna._close_approved=True;rna.close();checks.append('public RNA UI disables unavailable prediction while retaining document controls')
    checks.extend(protein_checks(window))
    report=dict(passed=True,native_window=True,checks=checks,captures=captures)
except Exception:
    import traceback
    report=dict(passed=False,error=traceback.format_exc(),checks=checks,captures=captures)
finally:
    for i in range(window._tabs.count()):window._tabs.widget(i).core._set_dirty(False)
    window.close()
(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report));sys.exit(0 if report['passed'] else 1)
