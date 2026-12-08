"""Frozen-app checks for live primer input and literal Sequence duplex tracks."""
def run(window):
    import copy
    from PySide6.QtWidgets import QApplication
    from core.sequence import Sequence
    from core.primers import Primer, reverse_complement
    from ui.primer_panel import PrimerEditDialog
    from ui.sequence_viewer import SequenceViewer
    checks=[];oligo='ACGTTGCAAGTCCTGA'
    for strand in (1,-1):
        source=Sequence(seq='CCCC'+(oligo if strand==1 else reverse_complement(oligo))+'GGGG',topology='linear')
        before=copy.deepcopy(source.to_dict())
        dialog=PrimerEditDialog(parent=window,sequence=source)
        try:
            dialog.show();dialog._seq.setText('TTGG'+oligo);dialog.binding_preview.refresh();QApplication.processEvents()
            assert dialog.selected_binding_site()==(4,20,strand)
            assert [b.state for b in dialog.binding_preview.view.bases]==['unpaired']*4+['match']*16
            assert not dialog.grab().isNull() and source.to_dict()==before
        finally:dialog.close();dialog.deleteLater()
        checks.append(f'live primer input shows 5′ extension above matching footprint, strand {strand}, without modifying DNA')
        source.primers=[Primer(name='Tailed primer',sequence='TTGG'+oligo,start=4,end=20,strand=strand)]
        viewer=SequenceViewer(window)
        try:
            viewer.resize(1000,600);viewer.set_sequence(source);viewer.show();QApplication.processEvents()
            c=viewer.canvas();p,arrow,_,_=next(c._primer_geometry(0));items=list(c._primer_base_geometry(p,arrow,0))
            assert sum(state=='match' for _,_,state in items)==16
            assert any(text=='TTGG' and state=='unpaired' for _,text,state in items)
            assert all(c._primer_at(rect.center(),0) is p for rect,_,_ in items)
            assert not viewer.grab().isNull()
        finally:viewer.close();viewer.deleteLater()
    checks.append('Sequence view displays literal aligned primer bases and selectable raised tails on both strands')
    source=Sequence(seq='CCCC'+oligo[:5]+'A'+oligo[6:]+'GGGG',topology='linear')
    dialog=PrimerEditDialog(parent=window,sequence=source)
    try:
        dialog._seq.setText(oligo);dialog.binding_preview.minimum.setValue(8);dialog.binding_preview.mismatch.setChecked(True);dialog.binding_preview.refresh()
        assert dialog.selected_binding_site()==(4,20,1)
        assert dialog.binding_preview.view.bases[5].state=='mismatch'
        source.seq='C'*len(source);dialog.accept();assert dialog.result()==0 and 'Template changed' in dialog._hint.text()
    finally:dialog.close();dialog.deleteLater()
    checks.append('isolated-mismatch preview marks the changed base and stale template blocks saving')
    return checks
