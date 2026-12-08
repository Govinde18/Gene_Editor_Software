"""Native current match evidence on generated exact and partial templates."""
import sys,copy,json,random,os
os.environ['QT_QPA_PLATFORM']='windows'
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from PySide6.QtWidgets import QApplication
from PySide6.QtCore import Qt
from PySide6.QtTest import QTest
from core.engine import CoreEngine
from core.sequence import Sequence
from core.feature_library import FeatureLibrary
from ui.feature_library_dialog import FeatureLibraryDialog
from smart_tools.sequence_tracks import feature_translation_cells
rng=random.Random(31031)
DNA=''.join(rng.choice('ACGT') for _ in range(60))
import ui.theme as theme
app=QApplication([]);assert app.platformName()=='windows';app.setStyle('Fusion');theme.apply();out=Path('validation/preview-33-native');out.mkdir(exist_ok=True);checks=[]
def opened(text,qualifiers,similarity=False,topology='linear'):
    c=CoreEngine();c.set_sequence(Sequence(name='Generated match evidence review',seq=text,topology=topology))
    lib=FeatureLibrary([dict(name='Generated coding template',type='CDS',sequence=DNA,qualifiers=qualifiers,notes='Generated library notes; previous annotation is not new match evidence.')]);before=copy.deepcopy(lib.templates)
    d=FeatureLibraryDialog(c,lib,auto_detect=True);d.similarity.setChecked(similarity);d.show()
    for _ in range(200):
        QTest.qWait(50)
        if d.results:break
    assert d.results,d.status.text();return d,c,before
theme.set_dark(True)
d,c,before=opened('CCC'+DNA+'TTT',{'gge_match_identity':'not numeric','gge_match_coverage':'.1','citation':'Generated citation','inference':'Generated template source'})
assert d.matches.item(0,0).checkState()==Qt.Checked and d.results[0].qualifiers['gge_match_identity']=='1.000000'
assert 'Exact proposal' in d.proposal_label.text() and 'Match method: Exact DNA search' in d.proposal_details.toPlainText();assert d.library.templates==before and not c.sequence.features
assert d.grab().save(str(out/'exact-current-evidence-dark.png'));checks.append('an exact hit replaces malformed legacy scores and is presented as current exact evidence without changing its library template');d.reject()
mut=DNA[:25]+('A' if DNA[25]!='A' else 'C')+DNA[26:];theme.set_dark(False)
d,c,before=opened('CCC'+mut+'TTT',{'gge_match_identity':'1','gge_match_coverage':'1','citation':'Generated citation','inference':'Generated template source','translation':['OLDPROTEIN']},True)
assert d.matches.item(0,0).checkState()==Qt.Unchecked and not d.apply_button.isEnabled();assert 'Putative partial/similar' in d.proposal_label.text()
assert 'Citation: Generated citation' in d.proposal_details.toPlainText() and 'Template length (bp): 60' in d.proposal_details.toPlainText()
assert d.grab().save(str(out/'partial-provenance-light.png'));checks.append('partial-match review retains citation and template context while starting unchecked')
assert feature_translation_cells(d.review_preview.map.sequence)==[] and d.library.templates==before and not c.sequence.features
checks.append('putative partial annotations do not inherit full-template protein tracks or mutate source annotations');d.reject()
d,c,before=opened(DNA[30:]+'GGG'+DNA[:30],{'gge_match_identity':'.2','gge_match_coverage':'.3'},topology='circular')
d.review_preview.views.setCurrentIndex(1);app.processEvents();assert d.review_preview.viewer.get_selected_text()==DNA
assert d.results[0].qualifiers['gge_match_coverage']=='1.000000';assert d.grab().save(str(out/'origin-exact-coverage-light.png'));checks.append('origin-crossing exact hits retain full coverage evidence and both selected DNA segments');d.reject()
from ui.annotation_inspector import AnnotationInspector
from unittest.mock import patch
seen=[]
def inspect_window(i):
    i.show();app.processEvents()
    assert i.details.isReadOnly() and i.reference_text==DNA
    assert 'Not yet added.' in i.details.toPlainText() and 'Match method: Exact DNA search' in i.details.toPlainText()
    assert i.grab().save(str(out/'full-proposal-details-light.png'))
    seen.append(i.reference_text);i.reject();return 0
d,c,before=opened(DNA[30:]+'GGG'+DNA[:30],{'citation':'Generated citation'},topology='circular')
with patch.object(AnnotationInspector,'exec',new=inspect_window):d.details_button.click()
assert seen==[DNA] and not c.sequence.features
checks.append('full proposal details expose complete source information and origin-crossing reference DNA without adding annotations')
d.review_split.setSizes([850,350]);d.detail_split.setSizes([180,240]);app.processEvents()
assert d.proposal_label.height()>=d.proposal_label.heightForWidth(d.proposal_label.width())
assert d.proposal_details.height()>90
assert d.grab().save(str(out/'resizable-review-light.png'))
checks.append('wrapped proposal summaries remain visible and source notes can be expanded with the vertical splitter')
d.reject()
theme.set_dark(True)
d,c,before=opened(DNA+'GGG'+DNA,{'citation':'Generated bulk-review citation'})
assert len(d.results)==2
d.uncheck_button.click();assert all(d.matches.item(i,0).checkState()==Qt.Unchecked for i in range(2))
d.matches.item(1,0).setCheckState(Qt.Checked)
d.result_filter.setText('1–60');app.processEvents();assert d.visible_matches()==[0]
d.check_exact_button.click();assert all(d.matches.item(i,0).checkState()==Qt.Checked for i in range(2))
d.uncheck_button.click();app.processEvents()
assert d.matches.item(0,0).checkState()==Qt.Unchecked and d.matches.item(1,0).checkState()==Qt.Checked
assert '1 checked match hidden' in d.checked_scope.text()
assert d.grab().save(str(out/'filtered-bulk-choices-dark.png'))
assert not c.sequence.features and not c.can_undo and d.library.templates==before
d.apply();assert len(c.sequence.features)==1 and c.sequence.features[0].start==63
c.undo();assert not c.sequence.features
checks.append('visible bulk choices retain hidden checks and apply the reviewed batch in one Undo step')
d.reject()
d,c,before=opened(DNA,{'citation':'Generated source guard'})
c.sequence.seq='N'+c.sequence.seq[1:];d.set_visible_checks(False)
assert not d.results and not d.check_exact_button.isEnabled() and not d.uncheck_button.isEnabled() and not c.sequence.features
checks.append('changed source DNA blocks bulk proposal choices and clears outdated review controls')
d.reject()
(out/'results.json').write_text(json.dumps(dict(passed=True,checks=checks),indent=2),encoding='utf-8');print(json.dumps(checks,indent=2))
