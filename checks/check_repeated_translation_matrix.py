"""Residue identity/geometry combinations and an annotated 200 kb responsiveness check."""
import os,sys,json,time
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtTest import QTest
from tests.test_repeated_translation_display import source
from core.sequence import Sequence
from core.features import Feature
from ui.sequence_viewer import SequenceViewer
app=QApplication([]);viewer=SequenceViewer();viewer.resize(1250,650);viewer.show();canvas=viewer.canvas();cases=residues=0
for reverse in (False,True):
    for copies in (2,3,4):
        s=source(reverse,copies);viewer.set_sequence(s);key=('cds',id(s.features[0]))
        for width in (10,20,30,60,90):
            canvas.set_line_width(width)
            for frames in ((),(1,),(-3,-2,-1,1,2,3)):
                for three in (False,True):
                    canvas.set_extended_options(True,False,frames,False,three,75,auto_frame=False)
                    cells=[cell for line in range(canvas.n_lines) for cell in canvas._translation_geometry(line*width,min(len(s),(line+1)*width)) if cell[0]==key]
                    assert len(cells)==5+copies and sorted(cell[1] for cell in cells)==list(range(5+copies))
                    assert ''.join(c[2] for c in sorted(cells,key=lambda c:c[1]))=='MK'+'G'*copies+'WP*'
                    for first_index,first in enumerate(cells):
                        for second in cells[first_index+1:]:
                            if first[3][1]==second[3][1]:assert not first[-1].intersects(second[-1])
                    for line in range(canvas.n_lines):
                        pm=canvas._render_line(line,canvas._line_width());assert pm.height()>0
                    cases+=1;residues+=len(cells)
# Full-length annotation exercises the new record and line-entry indexes, rather
# than timing only an unannotated DNA string.
big=Sequence(name='Generated annotated 200 kb',seq='ACGT'*50_000,topology='linear',features=[Feature(name='Large generated coding path',type='CDS',start=0,end=200_000)])
canvas.set_extended_options(True,False,(),False,False,75,auto_frame=False);canvas.set_line_width(60);started=time.perf_counter();viewer.set_sequence(big)
for _ in range(1000):
    QTest.qWait(10)
    if canvas.sequence is big:break
assert canvas.sequence is big
canvas.scroll_to(100_000);canvas.viewport().repaint();app.processEvents();elapsed=time.perf_counter()-started
assert len(canvas._protein_records(('cds',id(big.features[0])))[0])==66_666 and elapsed<10,elapsed
viewer.close();report=dict(passed=True,cases=cases,rendered_residues=residues,annotated_200kb_load_scroll_paint_seconds=round(elapsed,3),annotated_200kb_records=66_666,limits='Generated display data only; two strands, 2/3/4 repeated codons, five widths, three frame selections and one/three-letter modes. Timing is one local annotated fixture, not a universal guarantee.')
Path('validation/preview-44-display-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
