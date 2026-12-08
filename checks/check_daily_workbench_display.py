"""Generated native Windows captures of reviewed editing and source-coordinate Focus."""
import os,sys,json,copy,random
from pathlib import Path
from unittest.mock import patch
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.main_window import MainWindow
from ui.insert_bases_dialog import InsertBasesDialog
from tests.test_window_view_shortcuts import Store
from ui import theme
app=QApplication([]);out=root/'validation/daily-workbench-native';out.mkdir(exist_ok=True);captures=[];original=theme.is_dark()
rng=random.Random(7401);dna=''.join(rng.choices(['GCT','GGT','CTG','ATG','TTC','GAA','CAG','CGT','ACC','TAT','AAC','GAC'],k=2000))
source=Sequence(name='Generated daily editing review',seq=dna,topology='circular',features=[Feature(name='Reporter',type='CDS',start=180,end=1950,color='#9cda85'),Feature(name='Promoter',type='promoter',start=30,end=170,color='#93bfe6')],primers=[Primer(name='Reporter.FOR',sequence=dna[210:230],start=210,end=230)])
for dark in (False,True):
    label='dark' if dark else 'light'
    with patch('ui.main_window.QSettings',return_value=Store()):window=MainWindow()
    theme.set_dark(dark);window.resize(1280,760);window.core.set_sequence(source.clone());tab=window.current_tab();tab.set_nav(1);window.show();window.activateWindow();app.processEvents();QTest.qWait(80)
    viewer=tab.seq_viewer;canvas=viewer.canvas();before=copy.deepcopy(window.core.sequence.to_dict())
    def capture(widget,name):
        app.processEvents();QTest.qWait(80);path=out/f'{name}-{label}.png';assert widget.grab().save(str(path));captures.append(str(path.relative_to(root)))
    try:
        viewer.select_range(180,330);viewer.focus_region();canvas.setFocus();capture(window,'focused-sequence')
        viewer._focus_controls.start.setValue(5911);viewer._focus_controls.end.setValue(90);viewer._focus_controls.apply();capture(window,'origin-focused-sequence')
        viewer._focus_controls.close_focus();canvas.set_caret(210)
        dialog=InsertBasesDialog(viewer,'>Generated_donor\nACGTACGTACGTACGTACGTACGTACGT');dialog.show();capture(dialog,'insert-bases');dialog.reject();dialog.deleteLater();app.processEvents()
        viewer.select_range(210,240);dialog=InsertBasesDialog(viewer,'',delete=True);dialog.show();capture(dialog,'delete-bases');dialog.reject();dialog.deleteLater();app.processEvents()
        assert window.core.sequence.to_dict()==before and not window.core.dirty
    finally:
        for index in range(window._tabs.count()):window._tabs.widget(index).core._set_dirty(False)
        window.close();window.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(original);(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,source_unchanged=True),indent=2));print('Reviewed editing and Focus: eight native captures; source unchanged')
