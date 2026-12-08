"""Generated display combinations; these checks do not predict reaction outcomes."""
import os,sys,json
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from core.sequence import Sequence
from core.features import Feature
from core.primers import reverse_complement
from ui.sequence_viewer import SequenceViewer
app=QApplication([]);viewer=SequenceViewer();viewer.resize(1050,600)
forward='ATG'+'GCC'*35+'TAA';text='CCC'*20+forward+'CCC'*25+reverse_complement(forward)+'CCC'*30
viewer.set_sequence(Sequence(seq=text,topology='circular',features=[Feature(name='Generated coding',type='CDS',start=60,end=174)]))
canvas=viewer.canvas();cases=0;orf_blocks=0;residues=0
for width in (30,60,90,120):
    canvas.set_line_width(width)
    for frames in ({1},{-1},{1,2,3},{-1,-2,-3},{1,2,3,-1,-2,-3},set()):
        for complement in (False,True):
            canvas.set_options(complement=complement)
            for orfs in (False,True):
                canvas.set_extended_options(True,orfs,frames,False,False,30,auto_frame=False)
                for line in range(canvas.n_lines):
                    g=canvas.line_geometry(line);start=line*width;end=min(len(text),start+width)
                    assert len(g.orf_rows)==len({o.frame-1+(0 if o.strand==1 else 3) for o,a,b in g.orf_entries})
                    for o,a,b in g.orf_entries:
                        assert a<end and b>start
                        assert g.orf_y+g.orf_rows[o.frame-1+(0 if o.strand==1 else 3)]*15+13<g.height
                        orf_blocks+=1
                    for key,index,amino,positions,strand,rect in canvas._translation_geometry(start,end):
                        assert rect.top()>=g.extra_y-2 and rect.bottom()<g.primer_bottom_y
                        assert all(0<=p<len(text) for p in positions)
                        residues+=1
                    pm=canvas._render_line(line,canvas._line_width());assert pm.height()>0
                assert bool(canvas._orfs)==orfs
                cases+=1
viewer.close()
report=dict(passed=True,cases=cases,rendered_orf_blocks=orf_blocks,rendered_residues=residues,limits='Generated circular DNA; four widths, six frame selections, complement on/off and ORF display on/off. Checks display bounds and reference coordinates, not experimental biology.')
Path('validation/preview-39-frame-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
