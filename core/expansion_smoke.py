"""Exercise expanded workflows inside the real packaged runtime, using synthetic DNA."""
from pathlib import Path
import random,tempfile


def run(window):
    from core.sequence import Sequence
    from core.chromatogram import Chromatogram,correct_call,save_chromatogram,load_chromatogram
    from smart_tools.advanced_msa import align_engine
    from smart_tools.coverage import review_reads
    from smart_tools.plasmid_verify import verify_plasmid
    from smart_tools.contigs import assemble_reads
    from smart_tools.crispr import crisprscan,mit_score
    from core.primer_database import PrimerDatabase
    from core.common_features import published_library
    from ui.evidence_export import export_evidence_pdf
    from core.workspace_state import validate_workspace,reference_hash
    checks=[]
    for engine in ('MUSCLE','MAFFT'):
        for molecule,seqs in (('DNA',['ACGTCAGTACGT','ACGTCGTACGT','ACGTCAGTTCGT']),('protein',['MKLAVVA','MKLVVA','MRLAVVA'])):
            result=align_engine(['reference','sample one','sample two'],seqs,molecule=molecule,engine=engine)
            assert [r.replace('-','') for r in result['rows']]==seqs
            checks.append(engine+' native '+molecule+' alignment and row verification')
    rng=random.Random(192);ref=''.join(rng.choice('ACGT') for _ in range(240))
    coverage=review_reads(ref,['origin'],[ref[-35:]+ref[:35]],circular=True)
    assert coverage['covered']==70 and coverage['reads'][0]['wraps_origin'];checks.append('origin-spanning circular read coverage')
    rotated=ref[170:]+ref[:170];whole=verify_plasmid(ref,['consensus'],[rotated[:50]+'A'+rotated[50:]])
    assert whole['covered']==len(ref) and whole['reads'][0]['insertions'];validate_workspace(dict(reference_sha256=reference_hash(ref),read_alignment=whole),ref)
    checks.append('RapidFuzz circular plasmid insertion review and persistent evidence')
    contigs=assemble_reads([dict(name='left',sequence=ref[:160]),dict(name='right',sequence=ref[90:])])
    assert len(contigs['contigs'])==1 and contigs['contigs'][0]['consensus']==ref;checks.append('synthetic overlap assembly and consensus')
    assert round(crisprscan('CCCCCCCCCCCTGCTGATGCTAGATAAGGTTGTGA'),3)==.531 and mit_score('A'*20,'A'*20)==1
    checks.append('published CRISPRscan reference and MIT exact match')
    assert len(published_library().templates)>=4;checks.append('versioned public vector feature library')
    with tempfile.TemporaryDirectory() as folder:
        folder=Path(folder);db=PrimerDatabase(folder/'primers.sqlite')
        try:
            db.save_many([dict(name='synthetic',sequence='ACGTCAGT',labels=['check'])]);assert len(db.search('synthetic'))==1
        finally:db.close()
        checks.append('central primer SQLite library')
        trace=correct_call(Chromatogram('Synthetic trace','ACGT',[1,3,5,7],[30]*4,{b:list(range(10)) for b in 'ACGT'}),1,'T')
        save_chromatogram(trace,folder/'trace.ggetrace');assert load_chromatogram(folder/'trace.ggetrace').qualities[1] is None
        checks.append('edited trace native save with raw evidence and unknown corrected quality')
        result=export_evidence_pdf(folder/'evidence.pdf',['reference','sample'],['ACGT'*300,'ACGT'*300]);assert result['pages']>1
        checks.append('complete paginated alignment evidence PDF')
    tab=window.current_tab();before=tab.core.seq_str;tab.set_split_view(True)
    assert not tab.map.isHidden() and not tab.seq_viewer.isHidden() and tab.core.seq_str==before
    tab.set_split_view(False);checks.append('coordinated map and sequence split view')
    return checks
