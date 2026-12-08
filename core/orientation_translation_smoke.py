"""Packaged programmed-translation orientation, Golden Gate and native history checks."""
def run(window):
    import copy,random,tempfile
    from pathlib import Path
    from unittest.mock import patch
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer,reverse_complement
    from core.sequence_orientation import orient_sequence
    from core.engine import CoreEngine
    from smart_tools.translation_exceptions import translated_codons
    from ui.cloning_panel import GoldenGateTab
    from ui.sequence_orientation_dialog import SequenceOrientationDialog
    rng=random.Random(4309);text=''.join(rng.choice('ACGT') for _ in range(80));text='AGCCTAA'+text[7:75]+'ATGTG'
    source=Sequence(name='Generated origin construct',seq=text,features=[Feature(name='Origin Sec CDS',type='CDS',start=0,end=80,parts=[[75,80],[0,7]],qualifiers={'transl_except':'(pos:join(79..80,1),aa:Sec)'}),Feature(name='Repeated coding position',type='CDS',start=10,end=40,parts=[[10,24],[23,40]],qualifiers={'ribosomal_slippage':'','transl_except':'(pos:join(23..24,24),aa:OTHER)'})],primers=[Primer(name='Origin oligo',sequence='GGGG'+text[-6:]+text[:6],start=74,end=86)])
    before=copy.deepcopy(source.to_dict());expected=[[aa for aa,pos in translated_codons(source,f)] for f in source.features]
    for operation,origin in [('reverse_complement',0),('rotate_origin',1),('rotate_origin',23),('rotate_origin',78)]:
        result=orient_sequence(source,operation,origin)
        assert [[aa for aa,pos in translated_codons(result,f)] for f in result.features]==expected
        assert result.primers[0].sequence==source.primers[0].sequence and result._orientation_summary['verified_coding_features']==2
    assert source.to_dict()==before
    checks=['whole-DNA reversal and origin shifts retain exact local exception codons, repeated coding positions and ordered origin-primer oligos']
    dialog=SequenceOrientationDialog(source,'rotate_origin',78,parent=window)
    try:assert dialog.apply_button.isEnabled() and 'verified in 2 features' in dialog.summary.text() and source.to_dict()==before
    finally:dialog.close();dialog.deleteLater()
    core=CoreEngine();core.set_sequence(source.clone());core.orient_sequence('rotate_origin',78);after=copy.deepcopy(core.sequence.to_dict());core.undo();assert core.sequence.to_dict()==before;core.redo();assert core.sequence.to_dict()==after
    with tempfile.TemporaryDirectory() as folder:
        for suffix in ('.gge','.dna','.gb'):
            path=str(Path(folder)/('oriented'+suffix));core.save(path);reader=CoreEngine();reader.load_file(path)
            assert [[aa for aa,pos in translated_codons(reader.sequence,f)] for f in reader.sequence.features]==expected
    checks.append('orientation previews report verified features, Undo restores exact metadata, and native/DNA/GenBank reopening retains programmed proteins')
    raw=''.join(rng.choice('ACGT') for _ in range(100));raw=raw[:20]+'ATGTGA'+'GCC'*7+'TAA'+raw[50:]
    raw=raw.replace('GGTCTC','GGACTC').replace('GAGACC','GAAACC')
    assert 'GGTCTC' not in raw and 'GAGACC' not in raw
    donor=Sequence(name='Golden Gate exception source',seq=raw,topology='linear',features=[Feature(name='Sec donor CDS',type='CDS',start=20,end=50,qualifiers={'transl_except':'(pos:24..26,aa:Sec)'})]);g=GoldenGateTab(parent=window)
    try:
        with tempfile.TemporaryDirectory() as folder:
            source_path=str(Path(folder)/'generated.gge')
            with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=([source_path],'')),patch.object(CoreEngine,'parse_file',return_value=donor):g._load_files()
        g._table.setCurrentCell(0,0);g._flip();oriented=g._fragment_source(0);assert oriented.seq==reverse_complement(donor.seq)
        g._input_mode.setCurrentIndex(1);g._table.item(0,2).setText('AATG');g._table.item(0,3).setText('AATG');g._workflow.preview();QApplication.processEvents();product=g._workflow._product;assert product is not None,g._result.toPlainText()
        f=next(f for f in product.features if f.name=='Sec donor CDS');assert ''.join(aa for aa,pos in translated_codons(product,f))=='MU'+'A'*7+'*'
        checks.append('Golden Gate source flipping and successful PCR-tail assembly keep the declared exception protein through both coordinate changes')
    finally:g.close();g.deleteLater()
    invalid=source.clone();invalid.features[0].qualifiers['transl_except']='(pos:1..1000000000,aa:Sec)';snapshot=copy.deepcopy(invalid.to_dict())
    try:orient_sequence(invalid,'reverse_complement')
    except ValueError:pass
    else:raise AssertionError('Invalid positional annotations must not be silently re-expressed')
    assert invalid.to_dict()==snapshot
    checks.append('unsupported or oversized positional annotations reject a real orientation change without mutating the source')
    return checks
