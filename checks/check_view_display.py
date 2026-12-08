"""Native view-preference roundtrip using synthetic DNA only."""
import sys,tempfile,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import QCoreApplication,QEvent
from ui.main_window import MainWindow,NAV_SEQ
from ui.view_state import capture_display
from ui.sequence_display_controls import set_color_mode
import ui.theme as theme
app=QApplication([]);app.setStyle('Fusion');theme.apply();w=MainWindow();w.resize(1400,900);w.show()
w.core.new_sequence('Synthetic restored display','ATG'+'AAA'*80+'TAGGAATTCGGATCC','linear');tab=w.current_tab();v=tab.seq_viewer
v._set_translation_frames((-1,-2,-3));v._genetic_code=2;v._orf_minimum=30;v._act_three.setChecked(True);v._act_minimap.setChecked(False);v._canvas.set_line_width(70)
set_color_mode(v,'Nucleotide Colors');v._apply_options();tab.set_nav(NAV_SEQ)
tab.restriction_panel.restore_display_choice(dict(set='Common cloning enzymes',checked=['EcoRI','BamHI']))
v.goto(80);v.canvas()._select_parts([(80,89)]);expected=capture_display(tab)
out=Path('validation/preview-0.9.0-8-visual');out.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory() as folder:
    path=str(Path(folder)/'view.gge');tab.core.save(path);reopened=w.new_tab();reopened.core.load_file(path);app.processEvents()
    assert capture_display(reopened)==expected and reopened.seq_viewer._width_group.checkedAction().data()==70
    assert tuple(reopened.seq_viewer.get_selected_range())==(80,89)
    theme.set_dark(False);app.processEvents();assert w.grab().save(str(out/'restored-light.png'))
    theme.set_dark(True);app.processEvents();assert w.grab().save(str(out/'restored-dark.png'))
    assert reopened.seq_viewer._canvas._visible_frames=={-1,-2,-3};assert not reopened.core.dirty
    report=dict(passed=True,frames=sorted(reopened.seq_viewer._canvas._visible_frames),code=reopened.seq_viewer._genetic_code,width=reopened.seq_viewer._canvas._fixed_width,enzymes=reopened.restriction_panel.checked_enzymes())
    (out/'result.json').write_text(json.dumps(report,indent=2))
for i in range(w._tabs.count()):w._tabs.widget(i).core._set_dirty(False)
w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
print(json.dumps(report))
