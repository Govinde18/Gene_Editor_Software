"""Native Windows verification of joined domains and central-primer review."""
import sys,json,tempfile,random,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt,QCoreApplication,QEvent
from PySide6.QtTest import QTest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation,CompoundLocation,BeforePosition,AfterPosition
from core.sequence import Sequence
from core.protein import protein_from_record,ProteinDocument
from ui.main_window import MainWindow
from ui.protein_workspace import ProteinWorkspace
from ui.primer_database_dialog import PrimerDatabaseDialog
import ui.theme as theme

app=QApplication([]);app.setApplicationName('Domain Primer QA');app.setOrganizationName('Govinde QA');app.setStyle('Fusion');theme.apply()
out=Path('validation/preview-10-native');out.mkdir(exist_ok=True);checks=[]
record=SeqRecord(Seq('MKLAVVAGHDEK'*10),id='Synthetic joined domains',description='Native UI check')
record.features=[SeqFeature(CompoundLocation([SimpleLocation(BeforePosition(10),35),SimpleLocation(70,AfterPosition(105))]),type='Region',qualifiers={'region_name':['Joined domain']}),SeqFeature(SimpleLocation(40,60),type='Region',qualifiers={'region_name':['Separate domain']})]
protein=protein_from_record(record);p=ProteinWorkspace(ProteinDocument(protein));p.resize(1200,760);p.show();p.tabs.setCurrentWidget(p.feature_page);app.processEvents()
assert len(p.feature_page.map.boxes)==3
QTest.mouseClick(p.feature_page.map,Qt.LeftButton,pos=p.feature_page.map.boxes[1][0].center().toPoint());p.feature_page.copy_domain()
assert p.sequence_view.selection_ranges()==[[10,35],[70,105]];assert app.clipboard().text()==protein.sequence[10:35]+protein.sequence[70:105]
assert '<11..35' in p.feature_page.table.item(0,2).text();assert p.grab().save(str(out/'joined-domain-map.png'));checks.append('native joined-domain map preserves gaps and uncertain source bounds')
p.feature_page.show_sequence(0);app.processEvents();assert len(p.sequence_view.extraSelections())==1;assert p.grab().save(str(out/'joined-domain-residue-selection.png'));checks.append('native separated residue highlighting and exact copied peptide')
p._close_approved=True;p.close()
w=MainWindow();w.resize(1400,900);w.show();rng=random.Random(154);text=''.join(rng.choice('ACGT') for _ in range(180));w.core.set_sequence(Sequence(name='Synthetic primer target',seq=text,topology='circular'))
with tempfile.TemporaryDirectory() as folder:
    database=PrimerDatabaseDialog(w,Path(folder)/'primers.sqlite');database.database.save_many([dict(name='Forward control',sequence=text[20:40]),dict(name='Origin control',sequence=text[-7:]+text[:7]),dict(name='Unresolved control',sequence='ACGTNACGT'),dict(name='Missing control',sequence='A'*20)])
    database.refresh();database.show();database.table.selectAll();database.annotate();review=database._site_review;started=time.monotonic()
    while review.job.process is not None and time.monotonic()-started<15:QTest.qWait(50)
    assert review.result is not None,review.status.text();assert len(review.result['sites'])==2 and len(review.result['omitted'])==2
    assert review.grab().save(str(out/'primer-site-review.png'));checks.append('native central-library review computes full exact sites and explains omitted primers')
    row=next(i for i,s in enumerate(review.result['sites']) if s['primer']['name']=='Origin control');review.table.selectRow(row);review.show_site();app.processEvents()
    assert [list(r) for r in w.current_tab().seq_viewer.canvas().selected_ranges()]==[[173,180],[0,7]]
    review.check_all(False);review.table.item(row,0).setCheckState(Qt.Checked);review.apply();assert len(w.core.sequence.primers)==1;assert w.core.sequence.primers[0].name=='Origin control';w.core.undo();assert not w.core.sequence.primers;checks.append('origin-crossing navigation, checked-only apply and exact undo')
    database.close();app.processEvents()
w.core._set_dirty(False);w.close();w.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
