"""Packaged end-based mixed preparation and non-destructive file import."""
def run(window):
    import random,copy,tempfile
    from pathlib import Path
    from unittest.mock import patch
    from PySide6.QtCore import Qt,QCoreApplication,QEvent
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.features import Feature
    from core.file_io.project import write_project
    from core.experiment_history import unpack_snapshot
    from ui.cloning_panel import GoldenGateTab
    from cloning.golden_gate_scarless import prepared_document
    def dna(seed,n):
        rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
    def flanked(name,body,left,right,circular=False):
        result=Sequence(name=name,seq='GCGCGGTCTCA'+left+body+right+'TGAGACCGCGC',topology='circular' if circular else 'linear')
        result.features=[Feature(name=name+' retained marker',start=25,end=55)];return result
    vector_body=dna(9301,200);direct_body=dna(9302,100);pcr_body=dna(9303,90)
    vector=flanked('Generated vector',vector_body,'AATG','GCTT',True);direct=flanked('Generated direct donor',direct_body,'GCTT','CGAG')
    pcr=Sequence(name='Generated PCR donor',seq=pcr_body,topology='linear');core=CoreEngine();core.set_sequence(vector);before=copy.deepcopy(vector.to_dict());tool=GoldenGateTab(core=core,parent=window)
    try:
        tool._enzyme_combo.clear();tool._enzyme_combo.addItem('BsaI');tool.activate_mode(1)
        for row,(source,preparation) in enumerate(((direct,'digest'),(pcr,'pcr'))):
            tool._table.item(row,0).setText(source.name);tool._table.item(row,1).setText(source.seq);tool._table.item(row,1).setData(Qt.UserRole,dict(sequence=source.seq,source=source.to_dict(),gg_preparation=preparation))
        tool._table.setCurrentCell(0,0);tool._workflow.preview();product=tool._workflow._product
        assert product is not None,tool._result.toPlainText()
        assert product.seq=='AATG'+vector_body+'GCTT'+direct_body+'CGAG'+pcr_body
        assert [len(pair) for pair in tool._scarless_plan.primer_pairs]==[0,0,2]
        assert prepared_document(tool._scarless_plan,1).seq==direct.seq
        assert prepared_document(tool._scarless_plan,1,digested=True).seq=='GCTT'+direct_body+'CGAG'
        results=[];tool.product_ready.connect(lambda p,r:results.append(p));tool._workflow.assemble();nodes=results[0]._saved_provenance['nodes']
        assert sum(n['kind']=='pcr' for n in nodes)==1 and len(nodes[-1]['parents'])==3
        assert any(unpack_snapshot(n['snapshot']).seq==direct.seq for n in nodes)
        assert vector.to_dict()==before
        while tool._table.rowCount()<30:tool._add_row()
        for row in range(30):tool._table.item(row,1).setText(dna(9400+row,80))
        original=[tool._table.item(row,1).text() for row in range(30)]
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'prepared.gge';write_project(direct,path,[])
            with patch('PySide6.QtWidgets.QFileDialog.getOpenFileNames',return_value=([str(path)],'')),patch('PySide6.QtWidgets.QMessageBox.warning') as warning:tool._load_files()
            assert warning.called and [tool._table.item(row,1).text() for row in range(30)]==original
        return ['Golden Gate mixed PCR/direct preparation preserves exact digest ends, real prepared molecules, source features and only the actual PCR history step',
                'Golden Gate refuses file import into a full fragment list without overwriting any existing row']
    finally:tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
