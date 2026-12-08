import os,sys,copy,random,json,time
from pathlib import Path
from unittest.mock import patch
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
import RNA
from PySide6.QtWidgets import QApplication,QPushButton,QDialog
from PySide6.QtCore import QCoreApplication,QEvent
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.engine import CoreEngine
from core.primers import Primer,reverse_complement
from ui.cloning_panel import GibsonTab
from ui.main_window import MainWindow
from tests.test_window_view_shortcuts import Store
from ui import theme
app=QApplication([])
with patch('ui.main_window.QSettings',return_value=Store()):owner=MainWindow()
out=root/'validation/preview-70-native';out.mkdir(exist_ok=True);captures=[];initial=theme.is_dark()
rng=random.Random(7044);dna=''.join(rng.choices('ACGT',k=600));payload=''.join(rng.choices('ACGT',k=80))
for dark in (False,True):
 theme.set_dark(dark);label='dark' if dark else 'light'
 source=Sequence(name='Generated vector',seq=dna,topology='circular',primers=[Primer(name='Saved vector F',sequence=dna[100:120],start=100,end=120),Primer(name='Saved vector R',sequence=reverse_complement(dna[480:500]),start=480,end=500,strand=-1)])
 core=CoreEngine();core.set_sequence(source);before=copy.deepcopy(source.to_dict());w=GibsonTab(core,lambda:None,parent=owner);w.resize(1100,760);w.refresh();w.show();app.processEvents()
 def capture(widget,name):
  app.processEvents();QTest.qWait(100);path=out/(name+'.png');assert widget.grab().save(str(path));captures.append(str(path.relative_to(root)))
 try:
  w.gibson.vector_preparation.setCurrentIndex(1);w._lin_mode.setCurrentIndex(3);w._replace_start.setValue(201);w._replace_end.setValue(260);w._insert.text.setPlainText(payload);w._overlap_tm.setValue(20);w._workflow.preview();assert len(w.gibson.plan.primers)==4
  w._workflow.tabs.setCurrentIndex(0);capture(w,'vector-controls-'+label)
  def review(dialog):
   dialog.show();dialog.activateWindow();app.processEvents();dialog._fwd_combo.setCurrentIndex(1);dialog._rev_combo.setCurrentIndex(2);dialog._run()
   deadline=time.monotonic()+40
   while not dialog._plans and time.monotonic()<deadline:QTest.qWait(100)
   assert len(dialog._plans)==1,dialog._status.text()
   dialog._products.setCurrentIndex(1);assert dialog.result.size==400
   capture(dialog,'vector-primer-review-'+label)
   next(b for b in dialog.findChildren(QPushButton) if b.text()=='Use PCR Product as Vector').click()
   return QDialog.Accepted
  with patch('ui.pcr_window.PCRWindow.exec',review):w.gibson.amplify_vector()
  assert w.gibson.source().seq==dna[100:500]
  assert 'pcr_review' in w.gibson.source().file_metadata
  w._insert.text.setPlainText(dna[480:500]+payload+dna[100:120]);w._insert.gibson_pcr.setChecked(False);w._overlap_tm.setValue(20);w._workflow.preview()
  assert w._workflow._product.seq==dna[100:500]+payload,w._result.toPlainText()
  w._workflow.tabs.setCurrentIndex(2);capture(w,'assembled-product-'+label)
  assert source.to_dict()==before
 finally:w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
theme.set_dark(initial);owner.core._set_dirty(False);owner.close();owner.deleteLater();app.processEvents()
(out/'report.json').write_text(json.dumps(dict(passed=True,captures=captures,pcr_product_length=400,assembled_product_length=480,source_unchanged=True,worker='Actual local PCR worker, selected saved primers, reviewed product accepted via visible button'),indent=2))
print('Native vector-primer workflow passed; six captures')
