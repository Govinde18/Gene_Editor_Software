"""Generated Windows large-letter/wide-line render measurements and captures."""
import os,sys,json,time,statistics,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='windows';root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from core.sequence import Sequence
from core.features import Feature
from ui.sequence_viewer import SequenceViewer,MAX_LINE_IMAGE_BYTES,MAX_SEQUENCE_CACHE_BYTES
from ui import theme
app=QApplication([]);initial=theme.is_dark();out=root/'validation/sequence-render-workload';out.mkdir(exist_ok=True)
source=Sequence(name='Generated 160 kb render workload',seq='ACGT'*40000,features=[Feature(name=f'Generated coding region {i}',type='CDS',start=i*1000,end=i*1000+900) for i in range(150)])
before=copy.deepcopy(source.to_dict());v=SequenceViewer();v.resize(1100,700);v.set_sequence(source);v.show();QTest.qWait(100);c=v.canvas();results=[]
try:
    for dark in (False,True):
        theme.set_dark(dark);c.set_line_width(1000);c.set_font_size(24);v._set_translation_frames((1,2,3,-1,-2,-3));app.processEvents()
        samples=[]
        for index in range(12):
            c.scroll_overview_to(index*5000);start=time.perf_counter();c.viewport().repaint();app.processEvents();samples.append((time.perf_counter()-start)*1000)
        label='dark' if dark else 'light';path=out/(label+'.png');assert v.grab().save(str(path))
        cached=sum(pm.width()*pm.height()*4 for pm in c._cache.values())
        results.append(dict(palette=label,bases=len(source),font_points=24,fixed_width=1000,frames=6,median_repaint_ms=round(statistics.median(samples),3),maximum_repaint_ms=round(max(samples),3),cached_bytes=cached,cache_entries=len(c._cache),capture=str(path.relative_to(root))))
        assert cached<=MAX_SEQUENCE_CACHE_BYTES and all(pm.width()*pm.height()*4<=MAX_LINE_IMAGE_BYTES for pm in c._cache.values())
        assert source.to_dict()==before
finally:v.close();theme.set_dark(initial)
report=dict(passed=True,measurements=results,line_image_budget_bytes=MAX_LINE_IMAGE_BYTES,total_cache_budget_bytes=MAX_SEQUENCE_CACHE_BYTES,scope='This desktop only; generated DNA, worst supported width/font and six reading frames; not a SnapGene or cross-hardware timing comparison.')
(out/'report.json').write_text(json.dumps(report,indent=2));print(json.dumps(report))
