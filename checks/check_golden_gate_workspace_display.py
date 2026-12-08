"""Windows Golden Gate workflow regression and generated-fixture captures."""
import os,sys,json,copy,tempfile,unittest
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';os.environ['PYTHONIOENCODING']='utf-8'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from tests.test_golden_gate_workspace import GoldenGateWorkspaceTests
from tests.test_golden_gate_scarless import ScarlessGoldenGateTests,dna
from PySide6.QtCore import Qt,QSettings,QCoreApplication,QEvent
from PySide6.QtWidgets import QApplication,QDialog,QTabWidget
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.cloning_panel import GoldenGateTab
from ui.golden_gate_options import GoldenGateEnzymesDialog,GoldenGatePrimerOptions
from ui.golden_gate_junctions import GoldenGateJunctionDialog
from ui import theme
from unittest.mock import patch

result=unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in (ScarlessGoldenGateTests,GoldenGateWorkspaceTests)))
if not result.wasSuccessful():sys.exit(1)
app=QApplication.instance();app.setStyle('Fusion');theme.apply()
core=CoreEngine();core.set_sequence(Sequence(name='Generated backbone',seq=dna(301,350),topology='circular',features=[Feature(name='Backbone marker',start=10,end=55,type='CDS')]))
before=copy.deepcopy(core.sequence.to_dict());tool=GoldenGateTab(core=core);tool.activate_mode(1)
for i in range(2):
    source=Sequence(name=f'Generated insert {i+1}',seq=dna(300+i),topology='linear',features=[Feature(name=f'Insert {i+1} coding region',start=20,end=80,type='CDS')])
    tool._table.item(i,0).setText(source.name);item=tool._table.item(i,1);item.setText(source.seq);item.setData(Qt.UserRole,dict(sequence=source.seq,source=source.to_dict()))
tool.golden.input.start.setValue(90);tool.resize(1100,760)
out=Path('validation/preview-65-native-r3');out.mkdir(exist_ok=True);screens=[]

def capture(widget,name):
    widget.show();app.processEvents();QTest.qWait(450);assert widget.grab().save(str(out/(name+'.png')));screens.append(name)

try:
    with tempfile.TemporaryDirectory() as directory:
        for dark in (False,True):
            theme.set_dark(dark);palette='dark' if dark else 'light'
            tool._workflow.preview();assert tool._workflow._product is not None,tool._result.toPlainText()
            for index,title in ((0,'vector'),(1,'fragments'),(2,'product')):
                tool._workflow.tabs.setCurrentIndex(index);capture(tool,f'golden-gate-{title}-{palette}')
                if index==1:
                    tool._workflow.previews[1].views.setCurrentIndex(1);capture(tool,f'golden-gate-fragment-sequence-{palette}');tool._workflow.previews[1].views.setCurrentIndex(0)
            tool.resize(760,680);capture(tool,f'golden-gate-product-narrow-{palette}');tool.resize(1100,760)
            for dialog,title in ((GoldenGatePrimerOptions(tool,tool),'primer-options'),
                    (GoldenGateEnzymesDialog(tool,store=QSettings(str(Path(directory)/'settings.ini'),QSettings.IniFormat)),'enzyme-settings'),
                    (GoldenGateJunctionDialog(tool._scarless_plan.sources,tool._enzyme_combo.currentText(),True,tool._gg_offsets,tool),'junctions')):
                capture(dialog,f'golden-gate-{title}-{palette}');dialog.close();dialog.deleteLater()
            def inspect(dialog):
                tabs=dialog.findChild(QTabWidget)
                for index,title in ((0,'pcr'),(1,'digest')):
                    tabs.setCurrentIndex(index);capture(dialog,f'golden-gate-prepared-{title}-{palette}')
                dialog.close();return QDialog.Rejected
            with patch.object(QDialog,'exec',inspect):tool._inspect_gg_prepared(0)
            QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    assert core.sequence.to_dict()==before
    (out/'results.json').write_text(json.dumps(dict(passed=True,tests=result.testsRun,screens=screens,source_unchanged=True),indent=2),encoding='utf-8')
finally:tool.close()
