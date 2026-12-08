"""Windows checks and light/dark review for shared homology and direct vectors."""
import os,sys,json,copy,unittest
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';os.environ['PYTHONIOENCODING']='utf-8';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import RNA
from tests.test_golden_gate_workspace import GoldenGateWorkspaceTests
from tests.test_golden_gate_scarless import ScarlessGoldenGateTests,dna
from tests.test_golden_gate_direct_vector import DirectVectorModelTests,DirectVectorUITests,fixture
from tests.test_homology_method_workspaces import HomologyMethodWorkspaceTests
from tests.test_nebuilder_single_strand import SingleStrandModelTests,SingleStrandUITests,fixture as ss_fixture
from tests.test_single_strand_io import SingleStrandIOTests,SingleStrandDisplayTests,sample as ss_sample
from tests.test_homology_packaged_persistence import HomologyPackagedPersistenceTests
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

classes=(ScarlessGoldenGateTests,GoldenGateWorkspaceTests,DirectVectorModelTests,DirectVectorUITests,HomologyMethodWorkspaceTests,SingleStrandModelTests,SingleStrandUITests,SingleStrandIOTests,SingleStrandDisplayTests,HomologyPackagedPersistenceTests)
result=unittest.TextTestRunner(verbosity=2).run(unittest.TestSuite(unittest.defaultTestLoader.loadTestsFromTestCase(c) for c in classes))
if not result.wasSuccessful():sys.exit(1)
app=QApplication.instance();app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-67-native-r2');out.mkdir(exist_ok=True);screens=[];unchanged=True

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

from ui.sequence_viewer import SequenceViewer
for strand in (1,-1):
    parts,payload,ordered=ss_fixture(strand);core=CoreEngine();core.set_sequence(parts[0].source);before=copy.deepcopy(core.sequence.to_dict())
    tool=NEBuilderTab(core,lambda:None);tool.refresh();tool._lin_mode.setCurrentIndex(4);tool.resize(1100,760)
    tool._insert.text.setPlainText(ordered);tool._insert.name.setText('Generated ordered oligo')
    a=20 if strand==1 else 25
    source=Sequence(name='Generated ordered oligo',seq=ordered,topology='linear',features=[Feature(name='Oligo payload',start=a,end=a+len(payload),strand=strand)])
    source.file_metadata['strandedness']='single';tool._insert._source_sequence=source;tool._insert.source_changed.emit();tool._insert.orientation.setCurrentIndex(0 if strand==1 else 1)
    try:
        for dark in (False,True):
            theme.set_dark(dark);palette='dark' if dark else 'light';tag='forward' if strand==1 else 'reverse'
            tool._workflow.preview();assert tool._workflow._product.seq==core.sequence.seq+payload,tool._result.toPlainText()
            tool._workflow.tabs.setCurrentIndex(1);tool._workflow.previews[1].views.setCurrentIndex(1);capture(tool,f'ss-{tag}-source-{palette}')
            assert not tool._workflow.previews[1].viewer.canvas()._show_complement
            tool._workflow.tabs.setCurrentIndex(2);capture(tool,f'ss-{tag}-product-{palette}')
            def inspect(dialog):
                capture(dialog,f'ss-{tag}-ordered-{palette}');dialog.close();return QDialog.Rejected
            with patch.object(QDialog,'exec',inspect):tool.gibson.inspect_prepared(1)
            if strand==-1:
                options=HomologyOptionsDialog(tool,tool);capture(options,f'ss-options-{palette}');options.close();options.deleteLater()
                tool.resize(760,680);capture(tool,f'ss-reverse-product-narrow-{palette}');tool.resize(1100,760)
        assert core.sequence.to_dict()==before
    finally:tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
for dark in (False,True):
    theme.set_dark(dark);viewer=SequenceViewer();viewer.set_sequence(ss_sample());viewer.resize(1000,650)
    capture(viewer,'ss-sequence-'+('dark' if dark else 'light'));viewer.close();viewer.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

(out/'results.json').write_text(json.dumps(dict(passed=True,tests=result.testsRun,screens=screens,source_unchanged=unchanged),indent=2),encoding='utf-8')
