"""Synthetic packaged checks for tailed and mismatched library-primer evidence."""
import random,tempfile,time
from pathlib import Path


def run(window):
    from PySide6.QtTest import QTest
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.compatibility import content_fingerprint
    from core.primer_database import preview_library_annotation
    from core.file_io.project import write_project,read_project
    from ui.primer_site_review import PrimerSiteReview
    checks=[];rng=random.Random(13013);dna=''.join(rng.choice('ACGT') for _ in range(240));core=CoreEngine();core.set_sequence(Sequence(name='Synthetic library evidence',seq=dna,topology='circular'))
    entries=[dict(name='Tailed primer',sequence='TTTTTT'+dna[20:44])];w=PrimerSiteReview(core,entries,window)
    try:
        w.mode.setCurrentIndex(1);w.show();w.run();start=time.monotonic()
        while w.job.process is not None and time.monotonic()-start<30:QTest.qWait(30)
        assert w.result is not None,w.status.text();assert w.result['sites'][0]['prefix']=='TTTTTT' and not w.add.isEnabled()
        assert 'Oriented reference' in w.details.toPlainText();checks.append('packaged background primer-library search retains tailed-site evidence')
        w.min_match.setValue(18);assert w.result is None and w.table.rowCount()==0
        w.fingerprint=content_fingerprint(core.sequence);result=preview_library_annotation(core.sequence,entries,**w.options());w.completed(result);w.check_all(True);w.apply()
        assert core.sequence.primers[0].end-core.sequence.primers[0].start==24
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'review.gge';write_project(core.sequence,path,[]);assert read_project(path)[0].file_metadata['primer_library_review']['sites'][0]['prefix']=='TTTTTT'
        core.undo();assert not core.sequence.primers and 'primer_library_review' not in core.sequence.file_metadata
        checks.append('primer-site criteria, checked apply, native provenance and undo')
    finally:w.reject();w.deleteLater()
    mutated=dna[30:45]+('A' if dna[45]!='A' else 'C')+dna[46:54]
    result=preview_library_annotation(core.sequence,[dict(name='Mismatch',sequence='TTTTTT'+mutated)],mode='hybridization',allow_mismatch=True)
    site=next(s for s in result['sites'] if s['primer']['start']==30)
    assert site['mismatch_positions']==[22] and not site['checked'];checks.append('single internal mismatch reports ordered-oligo positions and requires selection')
    return checks
