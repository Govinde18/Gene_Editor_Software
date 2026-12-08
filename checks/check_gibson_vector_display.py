"""Native vector PCR/restriction review with generated source DNA."""
import os,sys,random,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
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
app=QApplication([]);out=root/'validation/preview-72-native';out.mkdir(exist_ok=True);captures=[];initial=theme.is_dark()
rng=random.Random(720);dna=lambda n:''.join(rng.choices('ACGT',k=n))
bases=dna(150)+'CCCGGG'+dna(444)
source=Sequence(name='Generated vector',seq=bases,topology='circular',features=[Feature(name='Marker',type='CDS',start=190,end=380),Feature(name='Origin',type='rep_origin',start=430,end=550)])
source.primers=[Primer(name='Vector.FOR',sequence=bases[100:120]),Primer(name='Vector.REV',sequence=rc(bases[480:500]))]
before=source.to_dict();payload=dna(80)
for dark in (False,True):
    theme.set_dark(dark);label='dark' if dark else 'light';core=CoreEngine();core.set_sequence(source.clone())
    dialog=QDialog();dialog.setWindowTitle('Gibson Assembly: Insert Fragment');dialog.resize(960,700);layout=QVBoxLayout(dialog);layout.setContentsMargins(6,6,6,6)
    tool=GibsonTab(core,lambda:None);layout.addWidget(tool);tool.refresh();tool._overlap_tm.setValue(20)
    p=tool.gibson.vector_controls;footer=tool.gibson.fragment_controls;footer.cancel.show();footer.close_after.show();dialog.show();app.processEvents()
    def capture(name):
        app.processEvents();QTest.qWait(120);path=out/(name+'-'+label+'.png');assert dialog.grab().save(str(path));captures.append(str(path.relative_to(root)))
    try:
        p.choose_mode(0);capture('vector-empty-primers')
        for i in range(2):p.choices[i].setCurrentIndex(i+1);p.choose_primer(i,i+1)
        p.review();assert p.prepared().seq==bases[100:500];capture('vector-pcr')
        preview=tool._workflow.previews[0];preview.views.setCurrentIndex(1);QTest.qWait(200);capture('vector-sequence');preview.views.setCurrentIndex(0)
        backbone=p.prepared().seq;tool._insert.text.setPlainText(backbone[-20:]+payload+backbone[:20]);tool._insert.gibson_pcr.setChecked(False);tool._workflow.preview()
        assert tool._workflow._product.seq==backbone+payload and len(tool._workflow._product)==480,tool._result.toPlainText()
        tool._workflow.tabs.setCurrentIndex(0);assert tool._workflow.name.parentWidget() is footer.product_footer
        tool._enz1.setCurrentText('SmaI');tool._enz2.setCurrentText('(none)');p.choose_mode(1);assert not p.isEnabled();assert p.sites.count()==1;capture('vector-restriction')
        assert tool._enz1.x()>=p.operations[0].x()+p.operations[0].width()
        scroll=p.sidebar.parentWidget()
        while not hasattr(scroll,'horizontalScrollBar'):scroll=scroll.parentWidget()
        assert scroll.horizontalScrollBar().maximum()==0
        assert core.sequence.to_dict()==before
    finally:
        p.timer.stop();footer.timer.stop();dialog.close();dialog.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(initial)
(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,source_unchanged=True,vector_amplicon=400,assembled_length=480),indent=2));print('Native vector checks passed; eight captures')
