"""Native Windows layout captures and invariants for the viewability update."""
import os,sys,json,copy,random
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication,QMenu
from PySide6.QtCore import QCoreApplication,QEvent,Qt
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer
from core.engine import CoreEngine
from ui.main_window import _FileTab
from ui.cloning_panel import GibsonTab
from ui.map_details import MapDetailsDialog,map_records
from ui import theme,motion
from restriction.digest import find_sites
from restriction.enzyme_db import ENZYME_DB
from ui.sequence_font_controls import fill_menu

root=Path(__file__).resolve().parents[1]
out=root/'validation'/os.environ.get('GOVINDE_NAV_REVIEW','navigation-display');out.mkdir(exist_ok=True)
app=QApplication.instance() or QApplication([]);captures=[];checks=[];initial_theme=theme.is_dark();initial_motion=motion.reduced()

def capture(widget,name):
    widget.show();app.processEvents();QTest.qWait(160)
    path=out/(name+'.png');assert widget.grab().save(str(path))
    captures.append(dict(name=name,path=str(path.relative_to(root)),width=widget.width(),height=widget.height()))

def dispose(widget):
    widget.close();widget.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

rng=random.Random(69069);dna=''.join(rng.choice('ACGT') for _ in range(12000))
sequence=Sequence(name='Generated navigation review',seq=dna,topology='circular',features=[
    Feature(name='Generated coding region',type='CDS',start=100,end=1801),
    Feature(name='Generated origin marker',type='rep_origin',start=11750,end=180),
    Feature(name='Generated joined annotation',start=2400,end=5200,parts=[[2400,2600],[5000,5200]])]+[
    Feature(name=f'Generated annotated region {i+1}',start=6000+i*80,end=6035+i*80,strand=1 if i%2 else -1) for i in range(55)],primers=[
    Primer(name='Generated forward primer with tail',sequence='GGATCC'+dna[200:220],start=200,end=220,strand=1),
    Primer(name='Generated reverse primer',sequence='ACGT'*5,start=650,end=670,strand=-1)])
tab=_FileTab();tab.core.set_sequence(sequence);tab.core._set_dirty(False)
sites=[site for name in ('EcoRI','BamHI','HindIII','AluI','HaeIII','MspI') for site in find_sites(sequence.seq,name,circular=True)]
tab._on_sites_changed(sites);before=copy.deepcopy(sequence.to_dict())
try:
    motion.set_reduced(True)
    for dark in (False,True):
        theme.set_dark(dark);palette='dark' if dark else 'light';tab.resize(1280,820)
        tab.set_split_view(False);tab.set_nav(0);capture(tab,f'map-{palette}')
        tab.set_nav(1);tab.seq_viewer.select_range(200,220);capture(tab,f'sequence-{palette}')
        tab.seq_viewer.canvas().set_font_size(18);tab.resize(1000,720);capture(tab,f'sequence-big-narrow-{palette}')
        checks.append(dict(name=f'sequence-narrow-width-{palette}',passed=tab.width()<=1000,actual=tab.width(),requested=1000))
        tab.seq_viewer.canvas().set_font_size(12);tab.resize(1280,820)
        for mode in ('top-bottom','side-by-side'):
            tab._split_layout.set_mode(mode);capture(tab,f'split-{mode}-{palette}')
        tab.set_split_view(False);tab.seq_viewer.canvas().set_line_width(73);capture(tab,f'custom-width-{palette}')
        tab.seq_viewer.canvas().set_line_width(None)
        menu=QMenu(tab);fill_menu(menu,lambda:tab.seq_viewer.canvas());capture(menu,f'font-menu-{palette}');dispose(menu)
        detail=MapDetailsDialog(map_records(tab.map.canvas),sequence.name,len(sequence),lambda:True,tab)
        capture(detail,f'map-details-{palette}');detail.search.setText('generated origin');capture(detail,f'map-details-filtered-{palette}');dispose(detail)
        tab.set_nav(0);app.processEvents();tab.resize(760,620);capture(tab,f'map-narrow-{palette}')
        checks.append(dict(name=f'map-narrow-width-{palette}',passed=tab.width()<=760,actual=tab.width(),requested=760))
        tab.resize(1280,820);tab.map.canvas.set_selection_parts([(11750,12000),(0,180)])
        tab.map.canvas.selection_changed.emit([(11750,12000),(0,180)])
        capture(tab,f'map-origin-selection-{palette}')
        tab._split_layout.set_mode('side-by-side');capture(tab,f'split-origin-selection-{palette}');tab.set_split_view(False)
        assert sequence.to_dict()==before
        checks.append(dict(name=f'source-invariant-{palette}',passed=True))
finally:dispose(tab)

core=CoreEngine();core.set_sequence(sequence.copy() if hasattr(sequence,'copy') else Sequence.from_dict(before));core._set_dirty(False)
tool=GibsonTab(core,lambda:None);tool.refresh();tool.resize(1100,760)
try:
    for dark in (False,True):
        theme.set_dark(dark);palette='dark' if dark else 'light'
        preview=tool._workflow.previews[0];preview.views.setCurrentIndex(1);preview.sync_source()
        preview.viewer.canvas().set_font_size(14);preview.viewer.canvas().set_line_width(65)
        capture(tool,f'gibson-vector-sequence-{palette}')
        assert core.sequence.to_dict()==before
        checks.append(dict(name=f'gibson-source-invariant-{palette}',passed=True))
finally:
    dispose(tool);theme.set_dark(initial_theme);motion.set_reduced(initial_motion)

report=dict(passed=all(item['passed'] for item in checks),checks=checks,captures=captures,reference='Native observations and official SnapGene view documentation; no exact proprietary animation timing claim',generated_data_only=True)
(out/'report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
print(json.dumps(dict(passed=report['passed'],checks=len(checks),captures=len(captures))))
sys.exit(0 if report['passed'] else 1)
