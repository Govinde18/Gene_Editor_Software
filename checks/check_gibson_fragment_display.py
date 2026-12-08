"""Native review captures for the compact Fragment page, using generated DNA."""
import os,sys,random,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows'
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA
from PySide6.QtWidgets import QApplication,QDialog,QVBoxLayout
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement as rc
from ui.cloning_panel import GibsonTab
from ui import theme

app=QApplication([]);out=root/'validation/preview-71-native-final';out.mkdir(exist_ok=True);captures=[]
rng=random.Random(710);dna=lambda n:''.join(rng.choices('ACGT',k=n))
vector=Sequence(name='Generated backbone',seq=dna(400),topology='linear')
source=Sequence(name='Reporter template',seq=dna(600),topology='circular',features=[Feature(name='Reporter',type='CDS',start=100,end=400,strand=1),Feature(name='Origin',type='rep_origin',start=450,end=560)])
source.primers=[Primer(name='Fragment.FOR',sequence=vector.seq[-20:]+source.seq[100:120]),Primer(name='Fragment.REV',sequence=rc(vector.seq[:20])+rc(source.seq[380:400]))]
before=source.to_dict();initial=theme.is_dark()
for dark in (False,True):
    theme.set_dark(dark);label='dark' if dark else 'light';core=CoreEngine();core.set_sequence(vector.clone())
    dialog=QDialog();dialog.setWindowTitle('Gibson Assembly: Insert Fragment');dialog.resize(960,660)
    layout=QVBoxLayout(dialog);layout.setContentsMargins(6,6,6,6);tool=GibsonTab(core,lambda:None);layout.addWidget(tool)
    tool.refresh();tool._lin_mode.setCurrentIndex(4);tool._overlap_tm.setValue(20)
    e=tool._insert;e.name.setText(source.name);e.text.setPlainText(source.seq);e._source_sequence=source.clone();e.source_changed.emit()
    p=tool.gibson.fragment_controls;p.cancel.show();p.close_after.show();tool._workflow.tabs.setCurrentIndex(1);dialog.show();app.processEvents()
    def capture(name):
        app.processEvents();QTest.qWait(100);path=out/(name+'-'+label+'.png');assert dialog.grab().save(str(path));captures.append(str(path.relative_to(root)))
    try:
        capture('empty-primers')
        for i in range(2):p.choices[i].setCurrentIndex(i+1);p.choose_primer(i,i+1)
        p.review();assert '340 bp' in p.status.text();capture('selected-primers')
        preview=tool._workflow.previews[1];preview.views.setCurrentIndex(1);app.processEvents();QTest.qWait(200);capture('sequence-primers');preview.views.setCurrentIndex(0)
        tool._workflow.preview();assert tool._workflow._product.seq==vector.seq+source.seq[100:400],tool._result.toPlainText()
        assert len(tool._workflow._product)==700 and source.to_dict()==before
        tool._workflow.tabs.setCurrentIndex(1);assert tool._workflow.assemble_button.isEnabled()
        dialog.resize(900,620);app.processEvents();capture('compact-ready')
        scroll=p.sidebar.parentWidget()
        while not hasattr(scroll,'horizontalScrollBar'):scroll=scroll.parentWidget()
        assert scroll.horizontalScrollBar().maximum()==0
        assert p.cancel.isVisible() and p.sequences[-1].isVisible()
    finally:
        p.timer.stop();dialog.close();dialog.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(initial)
(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,assembled_length=700,prepared_length=340,source_unchanged=True),indent=2))
print('Native fragment-primer checks passed; eight captures')
