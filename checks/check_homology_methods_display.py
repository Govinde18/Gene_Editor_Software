"""Windows checks and light/dark review for shared homology and direct vectors."""
import os,sys,json,copy,unittest
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';os.environ['PYTHONIOENCODING']='utf-8';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from tests.test_golden_gate_workspace import GoldenGateWorkspaceTests
from tests.test_golden_gate_scarless import ScarlessGoldenGateTests,dna
from tests.test_golden_gate_direct_vector import DirectVectorModelTests,DirectVectorUITests,fixture
from tests.test_homology_method_workspaces import HomologyMethodWorkspaceTests
from PySide6.QtWidgets import QApplication,QDialog,QTabWidget
from PySide6.QtTest import QTest
from PySide6.QtCore import QCoreApplication,QEvent
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.cloning_panel import GibsonTab,InFusionTab,NEBuilderTab,GoldenGateTab
from ui.homology_options_dialog import HomologyOptionsDialog
from ui.golden_gate_junctions import GoldenGateJunctionDialog
from ui import theme
from unittest.mock import patch

classes=(ScarlessGoldenGateTests,GoldenGateWorkspaceTests,DirectVectorModelTests,DirectVectorUITests,HomologyMethodWorkspaceTests)
result=unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in classes))
if not result.wasSuccessful():sys.exit(1)
app=QApplication.instance();app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-66-native-r2');out.mkdir(exist_ok=True);screens=[];unchanged=True

def capture(widget,name):
    widget.show();app.processEvents();QTest.qWait(450);assert widget.grab().save(str(out/(name+'.png')));screens.append(name)

for kind,tag in ((GibsonTab,'gibson'),(InFusionTab,'infusion'),(NEBuilderTab,'hifi')):
    core=CoreEngine();core.set_sequence(Sequence(name='Generated vector',seq=dna(101,400),topology='circular',features=[Feature(name='Vector coding region',type='CDS',start=20,end=80)]));before=copy.deepcopy(core.sequence.to_dict())
    tool=kind(core,lambda:None);tool.refresh();tool.resize(1100,760);tool._lin_pos.setValue(121)
    tool._insert.name.setText('Generated gene');tool._insert.text.setPlainText(dna(102,120));tool._insert._source_sequence=Sequence(name='Generated gene',seq=dna(102,120),topology='linear',features=[Feature(name='Donor coding region',type='CDS',start=10,end=100)])
    tool._insert.source_changed.emit();tool._insert.homology_prefix.setText('CT');tool._insert.homology_suffix.setText('GG')
    try:
        for dark in (False,True):
            theme.set_dark(dark);palette='dark' if dark else 'light';tool._workflow.preview();assert tool._workflow._product is not None,tool._result.toPlainText()
            tool._workflow.tabs.setCurrentIndex(1);tool._workflow.previews[1].views.setCurrentIndex(1);capture(tool,f'{tag}-fragment-sequence-{palette}')
            if kind is not GibsonTab:
                tool._workflow.tabs.setCurrentIndex(2);capture(tool,f'{tag}-product-{palette}')
                dialog=HomologyOptionsDialog(tool,tool);capture(dialog,f'{tag}-options-{palette}');dialog.close();dialog.deleteLater()
            if kind is NEBuilderTab:
                tool.resize(760,680);capture(tool,f'{tag}-product-narrow-{palette}');tool.resize(1100,760)
        assert core.sequence.to_dict()==before
    finally:tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

source,insert,backbone,expected=fixture();core=CoreEngine();core.set_sequence(source);before=copy.deepcopy(source.to_dict());tool=GoldenGateTab(core=core)
tool._enzyme_combo.clear();tool._enzyme_combo.addItem('BsaI');tool.activate_mode(0);tool._table.item(0,1).setText(insert.seq);tool.resize(1100,760)
try:
    for dark in (False,True):
        theme.set_dark(dark);palette='dark' if dark else 'light';tool._workflow.preview();assert tool._workflow._product.seq==expected
        tool._workflow.tabs.setCurrentIndex(0);capture(tool,f'golden-direct-vector-{palette}')
        tool._workflow.tabs.setCurrentIndex(2);capture(tool,f'golden-direct-product-{palette}')
        sources,key=tool._gg_sources_key();fixed={0:4,len(sources)-1:0}
        dialog=GoldenGateJunctionDialog(sources,key[0],True,tool._gg_offsets,tool,fixed=fixed);capture(dialog,f'golden-direct-junctions-{palette}');dialog.close();dialog.deleteLater()
        def inspect(dialog):
            tabs=dialog.findChild(QTabWidget)
            for i,title in ((0,'input'),(1,'digest')):tabs.setCurrentIndex(i);capture(dialog,f'golden-direct-prepared-{title}-{palette}')
            dialog.close();return QDialog.Rejected
        with patch.object(QDialog,'exec',inspect):tool._inspect_gg_prepared(0)
    assert core.sequence.to_dict()==before
finally:tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
(out/'results.json').write_text(json.dumps(dict(passed=True,tests=result.testsRun,screens=screens,source_unchanged=unchanged),indent=2),encoding='utf-8')
