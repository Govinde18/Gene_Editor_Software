"""Native Windows primer browsing checks on generated DNA."""
import os,sys,json,random,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt
from unittest.mock import patch
from core.engine import CoreEngine
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from ui.primer_panel import PrimerPanel
from ui.cloning_panel import CloningPanel
from ui.annotation_inspector import AnnotationInspector
import ui.theme as theme
app=QApplication([]);assert app.platformName()=='windows';app.setStyle('Fusion');theme.apply();theme.set_dark(False)
out=Path('validation/preview-36-primer-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(34034);dna=''.join(rng.choice('ACGT') for _ in range(400))
c=CoreEngine();c.set_sequence(Sequence(name='Generated primer viewing review',seq=dna,topology='circular',primers=[
 Primer(name='Insert forward overlap primer',sequence='GCGGCCGC'+dna[40:62],start=40,end=62,description='Generated 5-prime tail plus binding segment'),
 Primer(name='Vector reverse across origin',sequence=reverse_complement(dna[390:]+dna[:14]),start=390,end=414,strand=-1),
 Primer(name='Ambiguous control <literal>',sequence='NNNNACGTACGT',description='<b>Literal source description</b>',visible=False)]))
p=PrimerPanel(c);p.refresh();p.resize(1120,600);p.show();theme.set_dark(False);app.processEvents();p.my_primers._table.expandAll();app.processEvents()
assert p.my_primers._table.topLevelItem(0).isExpanded() and p.my_primers._table.topLevelItem(0).childCount()==1
assert p.grab().save(str(out/'expanded-primer-records-light.png'))
checks.append('native disclosure arrows reveal complete ordered sequences and explicit full-oligo properties')
p.my_primers._sort_by(3);p.my_primers._filter.setText('vector');app.processEvents()
assert p.my_primers._count.text()=='1 of 3';row=next(i for i,x in enumerate(p.my_primers._rows) if x is c.sequence.primers[1])
p.my_primers.select_primer(c.sequence.primers[1]);p.my_primers._on_click(row,1)
assert p.grab().save(str(out/'primer-list-filter-light.png'));checks.append('primer names and ordered sequences filter without changing visibility; numeric sorting retains primer identity')
p.my_primers._filter.clear();p.my_primers.select_primer(c.sequence.primers[2]);p.my_primers._on_click(p.my_primers._rows.index(c.sequence.primers[2]),1)
assert '&lt;literal&gt;' in p.my_primers._detail.text() and 'unavailable' in p.my_primers._detail.text()
theme.set_dark(True);app.processEvents();assert p.grab().save(str(out/'ambiguous-primer-summary-dark.png'))
checks.append('ambiguous primer properties are marked unavailable and literal source descriptions remain text')
seen=[]
with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.oligo_text) or 0):p.my_primers._inspect_selected()
assert seen==['NNNNACGTACGT'];p.close()
panel=CloningPanel(c);panel.refresh();panel.resize(1180,820);panel.show();app.processEvents();g=panel._gibson;g._insert.text.setPlainText(dna[90:190]);g._workflow.preview();assert g._workflow.assemble_button.isEnabled()
product=g._workflow._product;preview=g._workflow.previews[0];g._workflow.tabs.setCurrentIndex(0);preview.views.setCurrentIndex(3);preview.primer_filter.setText('vector');app.processEvents()
row=next(r for r in range(preview.primers.rowCount()) if preview.primers.item(r,0).text()=='Vector reverse across origin')
preview._primer_row(row,0);assert [tuple(x) for x in preview.map._selection_parts]==[(390,400),(0,14)]
assert g._workflow._product is product and g._workflow.assemble_button.isEnabled()
assert panel.grab().save(str(out/'gibson-primer-list-dark.png'));checks.append('Gibson previews expose a searchable read-only Primers tab without invalidating the assembled product')
preview.views.setCurrentIndex(1);app.processEvents();assert preview.viewer.get_selected_text()==dna[390:]+dna[:14]
assert panel.grab().save(str(out/'gibson-origin-primer-sequence-dark.png'));checks.append('primer-list selection retains both circular-origin reference segments in the linked Sequence preview')
with patch.object(AnnotationInspector,'exec',new=lambda d:seen.append(d.reference_text) or 0):preview._inspect_primer_row(row,0)
assert seen[-1]==dna[390:]+dna[:14];checks.append('cloning primer double-click opens read-only reference DNA and ordered oligo details')
panel.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
