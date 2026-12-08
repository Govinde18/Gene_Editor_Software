"""Packaged read-only saved evidence checks on generated reference DNA."""
import random,copy,tempfile
from pathlib import Path


def run(window):
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from core.primers import Primer
    from core.primer_database import preview_library_annotation
    from core.primer_review_archive import validate_review,export_review_tsv,review_status
    from core.file_io.project import write_project,read_project
    from ui.saved_primer_review import SavedPrimerReview
    checks=[];rng=random.Random(14014);dna=''.join(rng.choice('ACGT') for _ in range(240));core=CoreEngine();core.set_sequence(Sequence(name='Synthetic archived review',seq=dna,topology='circular'))
    result=preview_library_annotation(core.sequence,[dict(name='Origin tail',sequence='CCCCCC'+dna[230:]+dna[:14])],mode='hybridization')
    review=dict(version=1,**{k:result[k] for k in ('reference_sha256','length','circular','options','sites')});review['sites'][0]['checked']=True;core.sequence.primers=[Primer.from_dict(review['sites'][0]['primer'])];core.sequence.file_metadata['primer_library_review']=review;before=copy.deepcopy(core.sequence.to_dict())
    w=SavedPrimerReview(core,window)
    try:
        w.show();QApplication.processEvents();positions=[];w.position_requested.connect(positions.append);w.navigate();assert positions[0].end==254 and 'across origin' in w.details.toPlainText();assert not w.grab().isNull()
        checks.append('saved primer evidence reopens with circular-origin navigation')
        core.sequence.seq='N'+dna[1:];w.navigate();assert len(positions)==1 and not w.go.isEnabled();assert 'changed' in w.status.text();core.sequence.seq=dna;core.sequence.primers=[];w.refresh_status();assert w.go.isEnabled() and '0/1' in w.status.text()
        checks.append('changed references block saved navigation while missing annotation keys are reported separately')
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'saved.gge';write_project(core.sequence,path,[]);saved=validate_review(read_project(path)[0].file_metadata['primer_library_review']);text=export_review_tsv(saved,review_status(saved,core.sequence));assert 'saved_tm_celsius' in text and 'Origin tail' in text
        core.sequence.primers=[Primer.from_dict(review['sites'][0]['primer'])];assert core.sequence.to_dict()==before
        checks.append('read-only saved review and native/TSV evidence preservation')
    finally:w.reject();w.deleteLater()
    return checks
