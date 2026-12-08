"""Native draft-option and primer-review components before workspace wiring."""
import os,sys,random,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from core.engine import CoreEngine
from core.sequence import Sequence
from cloning.gibson import GibsonPrimer
from core.primers import reverse_complement
from ui.cloning_panel import GibsonTab
from ui.homology_options_dialog import HomologyOptionsDialog
from ui.cloning_primer_dialog import CloningPrimerDialog
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();theme.set_dark(False)
out=Path('validation/preview-35-components-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(35035);dna=''.join(rng.choice('ACGT') for _ in range(160))
c=CoreEngine();c.set_sequence(Sequence(name='Generated prepared vector',seq=dna,topology='circular'))
owner=GibsonTab(c,lambda:None);d=HomologyOptionsDialog(owner);d.show();app.processEvents()
d.controls['_preparation'].setCurrentIndex(1);d.controls['_allocation'].setCurrentIndex(1)
assert owner._preparation.currentIndex()==0 and owner._allocation.currentIndex()==0
assert d.grab().save(str(out/'draft-primer-options-light.png'));d.reject();assert owner._allocation.currentIndex()==0
checks.append('draft overlap and primer choices remain separate from the workspace until accepted')
p=GibsonPrimer('Generated reverse primer',dna[:20]+reverse_complement(dna[-25:]),dna[:20],reverse_complement(dna[-25:]))
theme.set_dark(True);review=CloningPrimerDialog(p,'Selected oriented template',dna,-1);review.show();app.processEvents()
assert review.details.isReadOnly() and review.evidence['reference']==dna[-25:]
assert review.grab().save(str(out/'tail-annealing-review-dark.png'))
review.tabs.setCurrentWidget(review.binding);review.binding.views.setCurrentIndex(1);app.processEvents()
assert review.binding.viewer.get_selected_text()==dna[-25:]
assert review.grab().save(str(out/'prepared-template-binding-dark.png'))
checks.append('primer review separates added tail and annealing DNA while showing the exact reverse template-end interval')
review.reject();owner.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
