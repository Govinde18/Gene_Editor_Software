"""Windows Gibson interaction tests and generated-fixture visual review."""
import os,sys,json,copy,unittest
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from tests.test_gibson_simulation import GibsonSimulationTests,GibsonWorkspaceTests,dna
from tests.test_sequence_flash_deadline import FlashDeadlineTests
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.cloning_panel import GibsonTab
from ui.homology_options_dialog import HomologyOptionsDialog
from ui import theme
result=unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in (GibsonSimulationTests,GibsonWorkspaceTests,FlashDeadlineTests)))
if not result.wasSuccessful():sys.exit(1)
app=QApplication.instance();app.setStyle('Fusion');theme.apply()
core=CoreEngine();core.set_sequence(Sequence(name='Generated backbone',seq=dna(200,550),topology='circular',features=[Feature(name='Backbone marker',start=130,end=250,type='CDS')]))
before=copy.deepcopy(core.sequence.to_dict());tool=GibsonTab(core,lambda:None);tool.refresh();tool.resize(1100,760)
out=Path('validation/preview-64-native');out.mkdir(exist_ok=True);screens=[]
def capture(widget,name):
    widget.show();app.processEvents();QTest.qWait(450);assert widget.grab().save(str(out/(name+'.png')));screens.append(name)
try:
    for dark in (False,True):
        theme.set_dark(dark);palette='dark' if dark else 'light'
        tool._workflow.previews[1].views.setCurrentIndex(0)
        tool.gibson.set_mode(1)
        for i in range(2):
            tool._inserts.list.setCurrentRow(i);tool._insert.name.setText(f'Generated insert {i+1}');tool._insert.text.setPlainText(dna(201+i));tool._insert.gibson_pcr.setChecked(True)
        tool.gibson.circular.setChecked(True);tool._workflow.preview();assert tool._workflow._product is not None,tool._result.toPlainText()
        for index,title in ((0,'vector'),(1,'fragments'),(2,'product')):
            tool._workflow.tabs.setCurrentIndex(index);capture(tool,f'gibson-{title}-{palette}')
            if index==1:
                tool._workflow.previews[1].views.setCurrentIndex(1);capture(tool,f'gibson-fragment-sequence-{palette}');tool._workflow.previews[1].views.setCurrentIndex(0)
        options=HomologyOptionsDialog(tool,tool);options.custom_lengths.setChecked(True);capture(options,f'gibson-options-{palette}');options.close();options.deleteLater()
        tool._workflow.tabs.setCurrentIndex(2);tool.resize(760,680);capture(tool,f'gibson-product-narrow-{palette}');tool.resize(1100,760)
        tool.gibson.set_mode(2);tool.gibson.circular.setChecked(False);tool._workflow.preview();assert not tool._workflow._product.is_circular
        capture(tool,f'gibson-linear-{palette}')
        tool._inserts.list.setCurrentRow(1);tool._inserts.remove();tool.gibson.circular.setChecked(True)
        shared=dna(211,25);tool._insert.text.setPlainText(shared+dna(212,160)+shared);tool._insert.gibson_pcr.setChecked(False)
        tool._workflow.preview();assert tool._workflow._product is not None and not tool.gibson.plan.primers
        capture(tool,f'gibson-direct-circle-{palette}')
    assert core.sequence.to_dict()==before
    (out/'results.json').write_text(json.dumps(dict(passed=True,tests=result.testsRun,screens=screens,source_unchanged=True),indent=2),encoding='utf-8')
finally:tool.close()
