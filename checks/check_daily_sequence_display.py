"""Native sequence-workspace review with generated DNA, no personal documents."""
import os,sys,json,random,copy
from pathlib import Path
from unittest.mock import patch
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement as rc
from ui.main_window import MainWindow
from tests.test_window_view_shortcuts import Store
from ui import theme
app=QApplication([]);out=root/'validation/daily-sequence-native';out.mkdir(exist_ok=True);captures=[];initial=theme.is_dark()
rng=random.Random(7301);codons=['GCT','GGT','CTG','ATG','TTC','GAA','CAG','CGT','ACC','TAT','AAC','GAC'];dna=''.join(rng.choices(codons,k=2400))
source=Sequence(name='Generated sequence review',seq=dna,topology='circular',features=[Feature(name='Promoter',type='promoter',start=30,end=170,color='#93bfe6'),Feature(name='Reporter',type='CDS',start=180,end=1950,color='#9cda85'),Feature(name='Reverse coding feature',type='CDS',start=2600,end=4100,strand=-1,color='#e6c47d')],primers=[Primer(name='Reporter.FOR',sequence=dna[210:230],start=210,end=230),Primer(name='Reporter.REV',sequence='ACCGGTTA'+rc(dna[1760:1780]),start=1760,end=1780,strand=-1)])
for dark in (False,True):
    theme.set_dark(dark);label='dark' if dark else 'light'
    with patch('ui.main_window.QSettings',return_value=Store()):w=MainWindow()
    theme.set_dark(dark)
    w.resize(1280,760);w.core.set_sequence(source.clone());w.current_tab().set_nav(1);w.show();w.activateWindow();app.processEvents();QTest.qWait(100)
    tab=w.current_tab();v=tab.seq_viewer;c=v.canvas();before=copy.deepcopy(w.core.sequence.to_dict())
    def capture(name):
        app.processEvents();QTest.qWait(100);path=out/(name+'-'+label+'.png');assert w.grab().save(str(path));captures.append(str(path.relative_to(root)))
    try:
        assert v._searchbar.isHidden() and not c._group_bases and c._ruler.width()==c.viewport().width()
        v.select_range(180,240);c.setFocus();capture('document-sequence')
        cells=[cell for cell in c._translation_geometry(0,c._bases_per_line) if cell[0][0]=='frame']
        assert cells;cell=cells[0];c._choose_protein(cell[0],cell[1]);c.scroll_to(cell[3][0]);capture('codon-selection');assert len(v.get_selected_text())==3
        v.focus_find();v._find.setText(dna[210:225]);v._navigate_find(1);capture('find-sequence');v._searchbar.hide()
        tab.set_nav(6);tool=tab.cloning_panel._gibson;preview=tool._workflow.previews[0];preview.views.setCurrentIndex(1);app.processEvents()
        preview.viewer.select_range(180,240);preview.viewer.canvas().setFocus();capture('cloning-preview')
        assert preview.viewer.canvas().horizontalScrollBar().maximum()==0
        assert w.core.sequence.to_dict()==before
    finally:
        for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
        w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(initial)
(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,source_unchanged=True,source_length=len(source)),indent=2));print('Native sequence review passed; eight captures')
