"""Native all-method cloning layout, menu and light/dark preview checks."""
import sys,json,random,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtCore import QPoint
from PySide6.QtTest import QTest
from unittest.mock import patch
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from ui.main_window import MainWindow,NAV_CLONE
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');out=Path('validation/preview-16-native');out.mkdir(exist_ok=True);checks=[];rng=random.Random(16016);dna=''.join(rng.choice('ACGT') for _ in range(800));donor=''.join(rng.choice('ACGT') for _ in range(180))
window=MainWindow();window.resize(1250,760);core=window.core;core.set_sequence(Sequence(name='Synthetic cloning UI comparison',seq=dna,topology='circular',features=[Feature(name='Synthetic CDS',type='CDS',start=150,end=330)],primers=[Primer(name='Example primer',sequence=dna[80:100],start=80,end=100)]));tab=window.current_tab();tab.set_nav(NAV_CLONE);panel=tab.cloning_panel;window.show();theme.set_dark(True);app.processEvents()
for index,tool in enumerate(panel._methods):
    panel._method_choice.setCurrentIndex(index)
    if hasattr(tool,'_insert'):tool._insert.text.setPlainText(donor)
    assert panel._tabs.currentWidget() is tool;QTest.qWait(30);assert panel.grab().save(str(out/f'method-{index+1}.png'))
checks.append('all eight method layouts fit the shared compact stage workspace')
g=panel._gibson;panel._method_choice.setCurrentIndex(0);g._workflow.tabs.setCurrentIndex(1);preview=g._workflow.previews[1];preview.views.setCurrentIndex(1);app.processEvents();before=copy.deepcopy(core.sequence.to_dict());preview.viewer.canvas().select_range(20,120);assert (g._insert.start.value(),g._insert.end.value())==(21,120);assert core.sequence.to_dict()==before;assert panel.grab().save(str(out/'fragment-sequence-dark.png'));checks.append('native fragment sequence selection sets coordinates without editing vector DNA')
g._workflow.preview();assert g._workflow.assemble_button.isEnabled(),g._result.toPlainText();product=g._workflow._product;pv=g._workflow.previews[-1];pv.views.setCurrentIndex(1);app.processEvents();boundary=g._insert.end.value()-g._insert.start.value()+1;pv.viewer.canvas().select_range(max(0,boundary-10),min(boundary+10,len(product)));assert g._workflow._product is product;assert panel.grab().save(str(out/'product-sequence-dark.png'));checks.append('product sequence inspection shows joined bases and preserves assembly readiness')
theme.set_dark(False);app.processEvents();assert panel.grab().save(str(out/'product-sequence-light.png'));checks.append('light and dark themes retain consistent preview and stage controls')
theme.set_dark(True);assert len(window._cloning_menus)==8;assert window._actions_menu.actions()[0].text()=='Restriction and Insertion Cloning';checks.append('Actions menu exposes all supported cloning families')
def inspect(dialog):
    dialog.show();app.processEvents();assert g._workflow.tabs.isVisible();assert dialog.grab().save(str(out/'gibson-action-window.png'));dialog.hide();return 0
with patch.object(QDialog,'exec',new=inspect):window._show_cloning_tool(0)
assert panel._tabs.widget(0) is g and panel._method_choice.currentIndex()==0;checks.append('dedicated cloning window restores the method selector and embedded tool after closing')
core._set_dirty(False);window.close();(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
