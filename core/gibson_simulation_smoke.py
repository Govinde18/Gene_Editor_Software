"""Frozen-application checks for the complete documented Gibson entry modes."""
def run(window):
    import random,copy
    from PySide6.QtWidgets import QApplication
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.experiment_history import validate_history,unpack_snapshot
    from ui.cloning_panel import GibsonTab
    from cloning.gibson_simulation import GibsonComponent,simulate_gibson
    rng=random.Random(6411);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
    core=CoreEngine();core.set_sequence(Sequence(name='Generated Gibson backbone',seq=dna(500),topology='circular'))
    before=copy.deepcopy(core.sequence.to_dict());tool=GibsonTab(core,lambda:None,window)
    try:
        insert=dna(140);tool.refresh();tool._insert.text.setPlainText(insert);tool._workflow.preview();p=tool._workflow._product
        assert p is not None and p.seq==insert+core.sequence.seq and len(p.primers)==2
        assert tool.gibson.prepared.rowCount()==2 and tool.gibson.diagram.plan is tool.gibson.plan
        assert len(tool.gibson.plan.overlap_temperatures)==2 and all(t>=48 for t in tool.gibson.plan.overlap_temperatures)
        checks=['Gibson insertion reconstructs literal PCR products, verifies overlap length/Tm and exposes prepared DNA plus ordered product primers']
        tool.gibson.set_mode(2);tool._workflow.preview();assert tool._workflow._product.seq==insert and len(tool.gibson.plan.components)==1
        products=[];tool.product_ready.connect(lambda p,r:products.append(p));tool._workflow.assemble();history=products[-1]._saved_provenance;validate_history(history)
        pcr=next(n for n in history['nodes'] if n['kind']=='pcr');prepared=unpack_snapshot(pcr['snapshot'])
        assert prepared.seq==tool.gibson.plan.pcr_products[0] and len(prepared.primers)==2 and products[-1].history_colors
        checks.append('single-fragment Gibson circularization records restorable source/PCR/assembly history, PCR primers and history colors without source edits')
        tool._inserts.add();second=dna(150);tool._insert.text.setPlainText(second);tool.gibson.circular.setChecked(False);tool._workflow.preview()
        assert tool._workflow._product.seq==insert+second and not tool._workflow._product.is_circular
        shared=dna(25);body=dna(100);direct=simulate_gibson([GibsonComponent(Sequence(seq=shared+body+shared),False)])
        assert direct.product.seq==shared+body and not direct.primers
        assert core.sequence.to_dict()==before
        menu=window._cloning_menus[0];assert {'Insert Fragment…','Insert Multiple Fragments…','Assemble Multiple Fragments…'}<={a.text() for a in menu.actions()}
        checks.append('all three Gibson menu entries, linear multi-fragment assembly and direct-overlap circularization are available in the packaged app')
        return checks
    finally:tool.close();tool.deleteLater();QApplication.processEvents()
