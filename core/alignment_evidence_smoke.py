"""Packaged evidence checks with generated rows and Stockholm markup."""
from pathlib import Path
import tempfile,json,copy


def run(window):
    from PySide6.QtWidgets import QApplication
    from core.alignment_document import AlignmentDocument
    from core.alignment_io import write_alignment,read_alignment,recover_alignment_metadata
    from core.alignment_evidence import starting_coordinates
    from core.recovery import decode_recovery
    from ui.alignment_workspace import AlignmentWorkspace
    checks=[];data=dict(format='gge-alignment',version=1,name='Synthetic evidence',molecule='DNA',names=['one','two'],rows=['AC--GT','AT--GT'],read_qualities=[[30,5,None,None,None,40],[30,30,None,None,30,30]],read_strands=[1,1]);data['source_coordinates']=starting_coordinates(data)
    document=AlignmentDocument(data);document.remove_gap_columns();assert document.record['read_qualities'][0]==[30,5,None,40];assert document.record['source_coordinates']['positions'][0]==[0,1,2,3]
    document.undo();assert document.record==data;document.keep_columns(1,5);assert document.record['read_qualities'][0]==[5,None,None,None]
    with tempfile.TemporaryDirectory() as folder:
        folder=Path(folder);path=folder/'evidence.ggealign';write_alignment(document.record,path);assert read_alignment(path)==document.record
        restored=decode_recovery(dict(format='govinde-recovery',version=1,kind='alignment',payload=document.record));assert restored==document.record;checks.append('column edits synchronize Phred/source tracks with native save and recovery')
        path=folder/'source.sto';path.write_text('# STOCKHOLM 1.0\n#=GF ID SyntheticFamily\n#=GF CC Retain source annotation\n#=GS one AC SYNTH001\none AC--GT\ntwo AT--GT\n#=GR one PP 99..87\n#=GC RF xx..xx\n//\n')
        stock=read_alignment(path);assert stock['stockholm']['gr'][0]['PP']=='99..87';path2=folder/'again.sto';write_alignment(stock,path2);assert read_alignment(path2)['stockholm']==stock['stockholm'];checks.append('Stockholm file, sequence and column annotation roundtrip')
        workspace=AlignmentWorkspace(data,window);workspace.show();workspace.quality.setChecked(True)
        # Select through the same column controls used by the UI. A deferred
        # width reflow restores these controls, not a direct inspector-only call.
        workspace.start.setValue(2);workspace.end.setValue(2);workspace.select_range();QApplication.processEvents()
        assert 'Phred quality: 5' in workspace.details.toPlainText(),workspace.details.toPlainText()
        workspace.start.setValue(5);workspace.end.setValue(5);workspace.select_range();QApplication.processEvents()
        assert 'unknown' in workspace.details.toPlainText(),workspace.details.toPlainText()
        assert not workspace.grab().isNull();workspace._close_approved=True;workspace.close();checks.append('alignment evidence inspector distinguishes known and unknown Phred values')
        target=folder/'guarded.afa';target.write_text('preserve')
        try:write_alignment(data,target)
        except ValueError:pass
        else:raise AssertionError('Lossy export was not reviewed')
        assert target.read_text()=='preserve';write_alignment(data,target,allow_loss=True);assert read_alignment(target)['rows']==data['rows'];checks.append('review-required export leaves destinations intact before approval')
        invalid=copy.deepcopy(data);invalid['rows']=['ACGT','ATGT'];path=folder/'legacy.ggealign';path.write_text(json.dumps(invalid));before=path.read_bytes();recovered=recover_alignment_metadata(path);assert 'read_qualities' not in recovered and 'quarantined_metadata' in recovered;assert path.read_bytes()==before;checks.append('legacy evidence recovery retains unverified metadata without guessed positions')
    return checks
