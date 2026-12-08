"""Native evidence inspector and edited Stockholm preview on synthetic data."""
import sys,tempfile,json,random
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from core.alignment_document import AlignmentDocument
from core.alignment_io import read_alignment,write_alignment
from smart_tools.contigs import assemble_reads
from core.sequence import COMPLEMENT
from ui.alignment_workspace import AlignmentWorkspace
import ui.theme as theme

app=QApplication([]);app.setStyle('Fusion');theme.apply();out=Path('validation/preview-11-native');out.mkdir(exist_ok=True);checks=[]
rng=random.Random(822);reference=''.join(rng.choice('ACGT') for _ in range(180));reverse=reference[60:].translate(COMPLEMENT)[::-1];quality=[30]*120;quality[70]=5
result=assemble_reads([dict(name='Forward read',sequence=reference[:120],qualities=quality),dict(name='Reverse read',sequence='AAA'+reverse+'TT',qualities=[1]*3+[30]*120+[1]*2)],min_overlap=40)
data=result['contigs'][0]['alignment'];w=AlignmentWorkspace(data);w.resize(1250,800);w.show();w.quality.setChecked(True);w.row.setCurrentIndex(data['names'].index('Reverse read'));w.start.setValue(71);w.end.setValue(71);w.select_range();app.processEvents()
assert 'Source position: 113 / 125' in w.details.toPlainText();assert 'reverse' in w.details.toPlainText();assert w.grab().save(str(out/'contig-source-evidence.png'));checks.append('reverse contig read maps to the original trimmed input call')
w.row.setCurrentIndex(0);w.start.setValue(71);w.end.setValue(71);w.select_range();app.processEvents();assert 'Phred quality: 5' in w.details.toPlainText();w.grab().save(str(out/'known-low-quality.png'));checks.append('native low-Phred marking and cell inspection')
w.start.setValue(61);w.end.setValue(120);w.trim();assert w.data['source_coordinates']['positions'][0][10]==70;w.step(False);assert w.data['rows']==data['rows'];checks.append('native trim and undo preserve read evidence');w._close_approved=True;w.close()
with tempfile.TemporaryDirectory() as folder:
    path=Path(folder)/'synthetic.sto';path.write_text('# STOCKHOLM 1.0\n#=GF ID SyntheticFamily\n#=GF CC Imported annotation remains reviewable\n#=GS one AC SYNTH001\none AC--GT\ntwo AT--GT\n#=GR one PP 99..87\n#=GC RF xx..xx\n#=GC SS_cons <<..>>\n//\n')
    document=AlignmentDocument(read_alignment(path));document.remove_gap_columns();a=AlignmentWorkspace(document.record);a.resize(1200,750);a.show();a.describe(0,0);app.processEvents();assert 'not a Phred score' in a.details.toPlainText();assert 'REVIEW' in a.details.toPlainText();assert a.grab().save(str(out/'stockholm-annotations.png'));a._close_approved=True;a.close();checks.append('Stockholm inspector preserves annotation semantics and flags edited structures')
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2));print(json.dumps(checks,indent=2))
