"""Packaged imported-fragment previews and coordinate-backed product annotations."""
def run(window):
    import copy,random
    from unittest.mock import patch
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer
    from ui.cloning_panel import GoldenGateTab
    from cloning.golden_gate_design import prepare_golden_gate
    from cloning.golden_gate import GoldenGateAssembly
    from core.cloning_annotations import transfer_golden_gate
    def dna(seed,n):
        rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
    sources=[]
    for name,text in [('A',dna(11,70)),('B',dna(12,85))]:
        sources.append(Sequence(name=name,seq=text,topology='linear',features=[Feature(name=name+' marker',type='CDS',start=10,end=40)],primers=[Primer(name=name+' oligo',sequence=text[8:28],start=8,end=28)]))
    before=copy.deepcopy([s.to_dict() for s in sources]);g=GoldenGateTab(parent=window)
    try:
        with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=(['A.gge','B.gge'],'')),patch.object(CoreEngine,'parse_file',side_effect=sources):g._load_files()
        preview=g._workflow.previews[0];assert preview.features.rowCount()==1 and preview.primers.rowCount()==1
        from PySide6.QtWidgets import QApplication
        preview.views.setCurrentIndex(1);QApplication.processEvents();preview.viewer.canvas().select_range(10,25)
        record=preview.map.sequence;g._table.setCurrentCell(1,2);g._table.item(1,2).setText('GCTT')
        assert preview.map.sequence is record and preview.viewer.get_selected_range()==(10,25)
        g._flip();oriented=g._fragment_source(1);assert oriented.primers[0].sequence==sources[1].primers[0].sequence and oriented.primers[0].strand==-1
        g._flip();assert [g._fragment_source(i).seq for i in range(2)]==[s.seq for s in sources]
        checks=['Golden Gate imported fragments immediately show copied features and primers; reverse-complement roundtrips preserve ordered oligos']
        g._input_mode.setCurrentIndex(1)
        for row,(left,right) in enumerate([('AATG','GCTT'),('GCTT','AATG')]):g._table.item(row,2).setText(left);g._table.item(row,3).setText(right)
        g._workflow.preview();product=g._workflow._product;assert product is not None,g._result.toPlainText()
        assert len(product.features)==4 and len(product.primers)==2
        assert 'Annotations retained: 2 features, 2 primers' in product.comments
        assert [s.to_dict() for s in sources]==before
        g._table.item(0,1).setText('N'+sources[0].seq[1:]);assert g._workflow._product is None
        assert g._workflow.previews[0].features.rowCount()==1  # selected B remains annotated
        checks.append('Golden Gate PCR product retains verified source annotations and DNA edits clear stale assembly readiness')
        one='AATG'+dna(8,70)+'GCTT';two='GCTT'+dna(9,75)+'CGCT'
        prepared,_,_=prepare_golden_gate([('same',one,'AATG','GCTT'),('same',two,'GCTT','CGCT')],terminal_overhangs=True)
        result=GoldenGateAssembly().simulate(prepared[::-1],circular=False);assert result.success and [f.source_index for f in result.fragments]==[1,0]
        records=[Sequence(seq=two,features=[Feature(name='Second source',start=10,end=30)]),Sequence(seq=one,features=[Feature(name='First source',start=10,end=30)])]
        product=result.to_sequence(circular=False);counts=transfer_golden_gate(result,product,records,pcr=True,terminal_overhangs=True)
        assert counts['features']==2
        for record in records:
            mapped=next(f for f in product.features if f.name==record.features[0].name)
            assert product.seq[mapped.start:mapped.end]==record.seq[10:30]
        checks.append('reordered linear Golden Gate parts with duplicate names retain their own source-row annotation coordinates')
        import tempfile
        from pathlib import Path
        from core.primers import save_primers
        from core.cloning_annotations import load_cloning_source
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'paired.gb');writer=CoreEngine();writer.set_sequence(sources[0].clone());writer.save(path)
            save_primers(path,[copy.deepcopy(sources[0].primers[0]),copy.deepcopy(sources[0].primers[0])])
            loaded=load_cloning_source(path)
            assert len(loaded.features)==1 and len(loaded.primers)==2 and loaded.primers[0] is not loaded.primers[1]
        checks.append('cloning file imports include paired GenBank primer records and retain duplicate record multiplicity')
        return checks
    finally:g.close();g.deleteLater()
