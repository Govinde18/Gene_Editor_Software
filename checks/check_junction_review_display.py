"""Native circular/internal junction selection and context-copy inspection."""
import sys,json,random,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from ui.cloning_panel import CloningPanel
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-17-native');out.mkdir(exist_ok=True);checks=[]
r=random.Random(17017);dna=''.join(r.choice('ACGT') for _ in range(600));insert=''.join(r.choice('ACGT') for _ in range(120));core=CoreEngine();core.set_sequence(Sequence(name='Synthetic junction review',seq=dna,topology='circular'));panel=CloningPanel(core);panel.resize(1150,780);panel.show();g=panel._gibson;g._insert.text.setPlainText(insert);g._workflow.preview();w=g._workflow;assert w._product is not None,g._result.toPlainText();product=w._product
w.junctions.selectRow(0);QTest.qWait(100);ranges=w.previews[-1].viewer.get_selected_ranges();assert len(ranges)==2;assert w.assemble_button.isEnabled();assert panel.grab().save(str(out/'circular-junction.png'));checks.append('circular-origin junction selects two context blocks while retaining the product')
w.step_junction(1);w.junction_flank.setValue(10);QTest.qWait(100);assert [tuple(x) for x in w.previews[-1].viewer.get_selected_ranges()]==[(110,130)];assert w._product is product;assert panel.grab().save(str(out/'internal-junction.png'));checks.append('next junction and flank controls select the declared internal boundary')
w.copy_selected_junction();assert '5′-' in app.clipboard().text() and 'Product SHA-256' in app.clipboard().text(),repr(app.clipboard().text());assert 'Assembly boundary review' in product.comments;checks.append('copied context and product Notes include sequence boundaries and evidence conventions')
theme.set_dark(False);app.processEvents();assert panel.grab().save(str(out/'internal-junction-light.png'));theme.set_dark(True)
core.sequence.seq='N'+dna[1:];w.step_junction(1);assert w._product is None and w.junctions.rowCount()==0 and not w.assemble_button.isEnabled();panel.close();checks.append('stale source DNA disables junction and assembly actions')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
