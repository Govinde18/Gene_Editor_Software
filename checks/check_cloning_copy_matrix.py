"""Exact primer-record copying across duplicate names, sorts and ambiguous tails."""
import os,sys,json,copy
from pathlib import Path
os.environ['QT_QPA_PLATFORM']='offscreen';sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt
from core.sequence import Sequence
from core.primers import Primer,reverse_complement
from ui.cloning_preview import CloningPreview
app=QApplication([]);dna='ACGTTGCAAGTCCTGA'*125;primers=[]
for i in range(64):
    start=20+i*27;anneal=dna[start:start+20];strand=1 if i%2==0 else -1
    if strand<0:anneal=reverse_complement(anneal)
    primers.append(Primer(name=f'Primer {i%5}',sequence='N'*(i%4)+'GGATCC'+anneal,start=start,end=start+20,strand=strand))
source=Sequence(seq=dna,topology='circular',primers=primers);before=copy.deepcopy(source.to_dict());preview=CloningPreview(coordinate_input=False);preview.map.set_sequence(source);preview.sync_source();preview.map.set_selection(60,80);copies=0
for column,order in [(0,Qt.AscendingOrder),(2,Qt.DescendingOrder),(1,Qt.AscendingOrder)]:
    preview.primers.sortItems(column,order)
    for index,primer in enumerate(primers):
        row=next(row for row in range(preview.primers.rowCount()) if preview.primers.item(row,0).data(Qt.UserRole)==index);preview.primers.selectRow(row);preview._copy_primer_row();assert app.clipboard().text()==primer.sequence;copies+=1
        assert preview.map._selection==(60,80)
assert source.to_dict()==before;preview.close();report=dict(passed=True,records=64,exact_copies=copies,sorts=3,limits='Both strands, duplicate names and IUPAC N-containing tails. Checks exact stored ordered oligos, retained map selection and unchanged source data; Copy does not predict binding or biological specificity.')
Path('validation/preview-50-copy-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
