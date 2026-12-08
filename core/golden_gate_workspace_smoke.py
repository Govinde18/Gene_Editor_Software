"""Packaged Golden Gate UI, exact assembly and restorable preparation checks."""
def run(window):
    import random,copy
    from PySide6.QtCore import QCoreApplication,QEvent
    from core.sequence import Sequence
    from core.engine import CoreEngine
    from core.primers import reverse_complement
    from core.primer_duplex import primer_duplex
    from core.experiment_history import unpack_snapshot
    from cloning.golden_gate_enzymes import GOLDEN_GATE_ENZYMES
    from cloning.golden_gate_design import prepare_golden_gate
    from cloning.golden_gate import GoldenGateAssembly
    from ui.cloning_panel import GoldenGateTab
    dna=lambda seed,n=100:''.join(random.Random(seed).choices('ACGT',k=n))
    prepared,primers,warnings=prepare_golden_gate([('One',dna(300),'AATG','GCTT'),('Two',dna(301),'GCTT','AATG')],'PaqCI',clamp='GC')
    result=GoldenGateAssembly('PaqCI').simulate(prepared)
    assert result.success and result.assembled_sequence=='AATG'+dna(300)+'GCTT'+dna(301)
    assert 'Esp3I' in GOLDEN_GATE_ENZYMES and len(GOLDEN_GATE_ENZYMES)>=9
    checks=['Expanded Golden Gate enzyme catalogue and explicit PCR upstream bases']
    core=CoreEngine();core.set_sequence(Sequence(name='Generated vector',seq=dna(301,350),topology='circular'))
    before=copy.deepcopy(core.sequence.to_dict());tool=GoldenGateTab(core=core)
    try:
        tool._enzyme_combo.clear();tool._enzyme_combo.addItem('BsaI');tool.activate_mode(1)
        for i in range(2):tool._table.item(i,1).setText(dna(300+i))
        tool.golden.input.start.setValue(90);tool._workflow.preview();product=tool._workflow._product
        assert product is not None,tool._result.toPlainText()
        assert product.seq==core.sequence.seq[:89]+dna(300)+dna(301)+core.sequence.seq[89:]
        assert len(tool._planned_primers)==6 and core.sequence.to_dict()==before
        for preview in tool._workflow.previews[:2]:
            assert len(preview.map.sequence.primers)==2
            for primer in preview.map.sequence.primers:
                bases=primer_duplex(preview.map.sequence,primer)
                assert any(b.state=='unpaired' for b in bases) and not any(b.state=='mismatch' for b in bases)
        checks.append('Golden Gate Vector/Fragments/Product exact insertion and source primer-tail overlays')
        emitted=[];tool.product_ready.connect(lambda product,report:emitted.append(product));tool._workflow.assemble()
        history=emitted[0]._saved_provenance
        assert len(history['nodes'])==11
        assert unpack_snapshot(history['nodes'][-1]['snapshot']).seq==product.seq
        assert sum(n['kind']=='pcr' for n in history['nodes'])==3
        assert sum(n['label'].startswith('Digest with BsaI') for n in history['nodes'])==3
        checks.append('Golden Gate restorable source/PCR/digest/assembly history')
    finally:
        tool.close();tool.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    # A conventional vector is digested directly; only the insert needs PCR.
    a,b,c,gene='ACGTGACA'*12,'GCTATACG'*12,'CTAGTACG'*12,'ATGCTACG'*12
    source=Sequence(name='Generated Type IIS vector',seq=a+'GCTT'+'T'+'GAGACC'+c+'GGTCTC'+'A'+'AATG'+b,topology='circular')
    core=CoreEngine();core.set_sequence(source);direct=GoldenGateTab(core=core)
    try:
        direct._enzyme_combo.clear();direct._enzyme_combo.addItem('BsaI');direct.activate_mode(0);direct._table.item(0,1).setText(gene)
        assert direct.golden.preparation.currentIndex()==1
        direct._workflow.preview();product=direct._workflow._product
        assert product is not None,direct._result.toPlainText()
        assert product.seq==a+'GCTT'+gene+'AATG'+b and len(direct._planned_primers)==2
        assert direct._scarless_plan.primer_pairs[0]==[]
        from cloning.golden_gate_scarless import prepared_document
        assert prepared_document(direct._scarless_plan,0).seq==source.seq
        assert prepared_document(direct._scarless_plan,0).is_circular
        captured=[];direct.product_ready.connect(lambda p,r:captured.append(p));direct._workflow.assemble()
        nodes=captured[-1]._saved_provenance['nodes'];assert sum(n['kind']=='pcr' for n in nodes)==1
        checks.extend(['Golden Gate automatically retains an existing Type IIS vector backbone and designs only insert PCR primers',
                       'Direct-vector inspection/history retain the real circular input and digest without inventing vector PCR'])
    finally:
        direct.close();direct.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    import sys
    from pathlib import Path
    base=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))
    for name in ('GIBSON_WORKFLOW_AUDIT.md','GOLDEN_GATE_WORKFLOW_AUDIT.md','HOMOLOGY_WORKFLOW_AUDIT.md','SINGLE_STRAND_WORKFLOW_AUDIT.md'):
        assert (base/'docs'/name).is_file(),name
    checks.append('Bundled Gibson, Golden Gate and homology component audits are available with the cloning guide')
    return checks
