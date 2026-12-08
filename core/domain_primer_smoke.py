"""Packaged checks for joined protein domains and reviewed library annotation."""
import tempfile,random
from pathlib import Path
from dataclasses import asdict


def run(window):
    from PySide6.QtWidgets import QApplication
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature,SimpleLocation,CompoundLocation,BeforePosition
    from core.protein import protein_from_record,ProteinDocument,save_protein,read_protein,export_protein_genpept
    from core.protein_locations import feature_parts,location_text
    from core.recovery import decode_recovery
    from ui.protein_workspace import ProteinWorkspace
    from core.primer_database import preview_library_annotation
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.compatibility import content_fingerprint
    from ui.primer_site_review import PrimerSiteReview
    checks=[]
    record=SeqRecord(Seq('MKLAVVAGHDEK'),id='Synthetic',description='Joined-domain runtime check')
    record.annotations['molecule_type']='protein';record.features=[SeqFeature(CompoundLocation([SimpleLocation(BeforePosition(1),4),SimpleLocation(8,11)]),type='Region',qualifiers={'region_name':['Joined domain']})]
    protein=protein_from_record(record)
    with tempfile.TemporaryDirectory() as folder:
        folder=Path(folder);save_protein(protein,folder/'joined.ggp');restored=read_protein(folder/'joined.ggp');export_protein_genpept(restored,folder/'joined.gp');again=read_protein(folder/'joined.gp')
        assert feature_parts(again.features[0])==[[1,4],[8,11]] and '<2..4' in location_text(again.features[0],again.sequence)
        recovered=decode_recovery(dict(format='govinde-recovery',version=1,kind='protein',payload=asdict(protein)));assert recovered==protein
        checks.append('joined protein native, GenPept and recovery roundtrips with uncertain bounds')
    workspace=ProteinWorkspace(ProteinDocument(protein),window);workspace.show();workspace.tabs.setCurrentWidget(workspace.feature_page);QApplication.processEvents()
    assert not workspace.feature_page.map.grab().isNull()
    assert len(workspace.feature_page.map.boxes)==2,len(workspace.feature_page.map.boxes)
    workspace.feature_page.show_sequence(0);assert workspace.sequence_view.selection_ranges()==[[1,4],[8,11]],workspace.sequence_view.selection_ranges()
    workspace.sequence_view.copy();assert QApplication.clipboard().text()=='KLAHDE';workspace._select_alignment_region(4,6);assert workspace.sequence_view.selection_ranges()==[[4,6]]
    workspace._close_approved=True;workspace.close();checks.append('joined-domain map and exact residue Copy without gap residues')
    rng=random.Random(154);text=''.join(rng.choice('ACGT') for _ in range(180));core=CoreEngine();core.set_sequence(Sequence(name='Synthetic primer review',seq=text,topology='circular'))
    entries=[dict(name='origin primer',sequence=text[-7:]+text[:7]),dict(name='ambiguous primer',sequence='ACGTNACGT')]
    result=preview_library_annotation(core.sequence,entries);assert len(result['sites'])==1 and len(result['omitted'])==1
    review=PrimerSiteReview(core,entries,window);review.fingerprint=content_fingerprint(core.sequence);review.completed(result);review.show();QApplication.processEvents()
    assert 'across origin' in review.table.item(0,3).text();review.apply();assert len(core.sequence.primers)==1;core.undo();assert not core.sequence.primers
    review.fingerprint=content_fingerprint(core.sequence);review.completed(result);core.sequence.name='Source changed';review.apply();assert not core.sequence.primers and review.result is None
    review.reject();review.deleteLater();checks.append('primer-site preview, omission report, checked apply, undo and stale-source rejection')
    return checks
