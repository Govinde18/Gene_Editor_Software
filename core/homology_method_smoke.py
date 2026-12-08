"""Packaged method-specific preparation, added bases and restorable history."""
def run(window):
    import random,copy
    from PySide6.QtCore import QCoreApplication,QEvent
    from PySide6.QtWidgets import QApplication
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.primer_duplex import primer_duplex
    from cloning.gibson_simulation import prepared_document
    from ui.cloning_panel import InFusionTab,NEBuilderTab
    dna=lambda seed,n:''.join(random.Random(seed).choices('ACGT',k=n))
    vector=Sequence(name='Generated method vector',seq=dna(101,400),topology='circular');gene=dna(102,120)
    core=CoreEngine();core.set_sequence(vector);before=copy.deepcopy(vector.to_dict());tools=[]
    try:
        for kind,method in ((InFusionTab,'In-Fusion'),(NEBuilderTab,'NEBuilder HiFi')):
            tool=kind(core,lambda:None,parent=window);tools.append(tool);tool.refresh();tool._lin_pos.setValue(121)
            tool._insert.text.setPlainText(gene);tool._insert.homology_prefix.setText('ct');tool._insert.homology_suffix.setText('gg')
            tool._preparation.setCurrentIndex(1);tool._workflow.preview();product=tool._workflow._product
            assert product is not None,tool._result.toPlainText()
            assert product.seq==vector.seq[:120]+'CT'+gene+'GG'+vector.seq[120:]
            assert tool._result.toPlainText().startswith(method+' simulation')
            assert product.file_metadata['homology_simulation']['method']==method
            assert len(tool._planned_primers)==4
            for primer in tool._workflow.fragment_map.sequence.primers:
                bases=primer_duplex(tool._workflow.fragment_map.sequence,primer)
                assert any(b.state=='unpaired' for b in bases) and not any(b.state=='mismatch' for b in bases)
            for i in range(2):
                chemistry=prepared_document(tool._plan,i).chemistry
                assert chemistry['dam']=='no' and chemistry['left_phosphate']=='no'
            if kind is InFusionTab:
                assert tool.gibson.mode.count()==2 and all(len(s)==15 for a,b,s in tool._plan.junctions)
            else:assert tool.gibson.mode.count()==3 and tool.gibson.supports_overlap_tm
            result=[];tool.product_ready.connect(lambda p,r:result.append(p));tool._workflow.assemble()
            assert result[-1]._saved_provenance['nodes'][-1]['label']==method
        assert vector.to_dict()==before
        from core.primers import reverse_complement
        from core.experiment_history import unpack_snapshot
        from core.file_io.snapgene_parser import decode_snapgene
        from core.file_io.snapgene_writer import encode_snapgene
        from core.file_io.genbank_parser import parse_genbank_text
        from core.file_io.genbank_writer import write_genbank
        from ui.sequence_viewer import SequenceViewer
        from restriction.digest import RestrictionDigestEngine
        import tempfile
        from pathlib import Path
        opened=Sequence(name='Generated prepared vector',seq=dna(911,400),topology='linear');payload=dna(912,17)
        ordered=reverse_complement(opened.seq[-20:]+payload+opened.seq[:25]);core2=CoreEngine();core2.set_sequence(opened)
        ss=NEBuilderTab(core2,lambda:None,parent=window);tools.append(ss);ss.refresh();ss._lin_mode.setCurrentIndex(4)
        ss._insert.text.setPlainText(ordered);ss._insert.orientation.setCurrentIndex(1);ss._insert.homology_strandedness.setCurrentIndex(1)
        ss._workflow.preview();assert ss._workflow._product is not None,ss._result.toPlainText()
        assert ss._workflow._product.seq==opened.seq+payload and not ss._plan.primers
        ss.gibson.copy_ordered_oligo();assert QApplication.clipboard().text()==ordered
        model=prepared_document(ss._plan,1);assert model.seq==ordered and model.file_metadata['strandedness']=='single'
        ss.gibson.link_history(ss._workflow._product)
        assert any(unpack_snapshot(n['snapshot']).seq==ordered and unpack_snapshot(n['snapshot']).file_metadata.get('strandedness')=='single' for n in ss._workflow._product._saved_provenance['nodes'])
        assert decode_snapgene(encode_snapgene(model)).file_metadata['strandedness']=='single'
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'ordered.gb';write_genbank(model,path);assert parse_genbank_text(path.read_text()).file_metadata['strandedness']=='single'
        viewer=SequenceViewer(parent=window);tools.append(viewer);viewer.set_sequence(model)
        assert not viewer.canvas()._show_complement and not viewer._act_enz.isEnabled()
        core3=CoreEngine();core3.set_sequence(model)
        try:RestrictionDigestEngine(core3).digest(['EcoRI'])
        except ValueError:pass
        else:raise AssertionError('Single-stranded DNA was accepted as a double-stranded digest')
        assert check_known_single_strand_rejections()==7
        return ['In-Fusion and NEBuilder share explicit preparation/inspection with method-specific controls, report and history identity',
                'Declared junction additions appear in ordered PCR tails and product DNA without changing templates or source primer bonds',
                'Homology PCR preparations retain unmethylated/unphosphorylated declarations and complete restorable PCR history',
                'NEBuilder single-strand insertion consumes both homology arms once and preserves the actual reverse-oriented ordered oligo in copy, inspection and linked history',
                'Single-strand SnapGene/GenBank declarations persist while the absent complement and restriction digestion remain unavailable',
                'Known single-strand source/selection flags block unsupported TOPO, TA/GC and Gateway cores without inventing a complementary strand']
    finally:
        for tool in tools:tool.close();tool.deleteLater()
        QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)


def check_known_single_strand_rejections():
    """Keep known ssDNA out of legacy double-stranded-core planners."""
    from core.sequence import Sequence
    from core.sequence_extract import extract_selection
    from cloning.topo import plan_topo
    from cloning.gateway import plan_gateway
    from cloning.multisite import plan_multisite
    from cloning.tail_cloning import plan_tail_cloning
    single=Sequence(name='Generated known single strand',seq='ACGT'*30,topology='linear')
    single.file_metadata['strandedness']='single'
    circle=single.clone();circle.topology='circular'
    double=Sequence(name='Generated double-stranded core',seq='GATC'*30,topology='linear')
    destination=double.clone();destination.topology='circular'
    selected=extract_selection(single,[(10,50)],'Generated single-strand selection')
    assert selected.file_metadata.get('strandedness')=='single'
    calls=[lambda:plan_topo(single,double.seq,activated=True),
           lambda:plan_topo(double,selected.seq,activated=True,donor=selected),
           lambda:plan_gateway(circle,double,'BP'),
           lambda:plan_gateway(destination,single,'BP'),
           lambda:plan_multisite(circle,[double,double],('attR1','attR2'),[('attL1','attL2')]*2),
           lambda:plan_multisite(destination,[double,single],('attR1','attR2'),[('attL1','attL2')]*2),
           lambda:plan_tail_cloning(circle,double.seq)]
    count=0
    for calculate in calls:
        try:calculate()
        except ValueError as error:
            assert 'double-stranded' in str(error),str(error)
            count+=1
        else:raise AssertionError('A known single strand was accepted as a double-stranded cloning core')
    return count
