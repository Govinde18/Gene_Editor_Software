"""Native integrated cloning primer design and draft settings review."""
import os,sys,random,json,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QScrollArea
from PySide6.QtCore import Qt
from unittest.mock import patch
from core.engine import CoreEngine
from core.sequence import Sequence
from core.features import Feature
from ui.cloning_panel import CloningPanel
from ui.cloning_primer_dialog import CloningPrimerDialog
from ui.homology_options_dialog import HomologyOptionsDialog
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();theme.set_dark(False)
out=Path('validation/preview-35-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(35035);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
c=CoreEngine();c.set_sequence(Sequence(name='Generated cloning review',seq=dna(400),topology='circular',features=[Feature(name='Generated backbone feature',type='gene',start=30,end=100)]))
panel=CloningPanel(c);panel.refresh();panel.resize(1180,780);panel.show();app.processEvents();g=panel._gibson;insert=dna(140);g._insert.text.setPlainText(insert)
g._preparation.setCurrentIndex(1);g._allocation.setCurrentIndex(1);g._workflow.preview();assert g._workflow.assemble_button.isEnabled() and len(g._planned_primers)==4
scroll=g._workflow.tabs.widget(2).findChildren(QScrollArea)[0];scroll.ensureWidgetVisible(g._primers);app.processEvents()
assert panel.grab().save(str(out/'gibson-primer-partitions-light.png'))
checks.append('Gibson vector-PCR and insert primer sequences show distinct added-tail and annealing segments in the product workspace')
product=g._workflow._product
settings=HomologyOptionsDialog(g,panel);settings.custom_lengths.setChecked(True);settings.show();app.processEvents()
assert settings.junctions.rowCount()==2 and settings.height()<=app.primaryScreen().availableGeometry().height()-30
assert settings.grab().save(str(out/'named-junction-options-light.png'));settings.reject();assert g._workflow._product is product
checks.append('draft primer options show named junction rows and cancellation keeps the ready product unchanged')
seen=[]
def capture(d):
 d.show();app.processEvents();assert d.details.isReadOnly() and d.evidence['full']==d.evidence['tail']+d.evidence['annealing']
 assert d.grab().save(str(out/'primer-tail-binding-dark.png'))
 d.tabs.setCurrentWidget(d.binding);d.binding.views.setCurrentIndex(1);app.processEvents()
 assert d.binding.viewer.get_selected_text()==d.evidence['reference']
 assert d.grab().save(str(out/'prepared-template-binding-dark.png'));seen.append(d.evidence);d.reject();return 0
theme.set_dark(True)
with patch.object(CloningPrimerDialog,'exec',new=capture):g._inspect_designed(3)
assert seen[0]['template']==insert and seen[0]['strand']==-1
checks.append('reverse designed-primer review retains the complete ordered oligo and exact template-end reference DNA')
g._primers.item(0,0).setText('Chosen vector forward')
with patch('ui.cloning_panel.QMessageBox.information') as message:g._add_primers()
assert 'Added 4 primers' in message.call_args.args[2] and g._workflow._product is product and g._workflow._current_preview()
assert g._primers.item(0,0).text()=='Chosen vector forward';c.undo();assert not c.sequence.primers and g._workflow._current_preview()
checks.append('installing the named primers preserves the assembly and design review, with all four removed by one Undo')
c.sequence.chemistry=dict(c.sequence.chemistry,dam='yes');c.emit('primers_changed',c.sequence.primers)
assert not g._workflow.assemble_button.isEnabled() and not g._primer_details.isEnabled()
checks.append('a chemistry change cannot be masked by a primer annotation notification')
panel.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
