"""Packaged cloning-primer review and source-annotation update checks."""
def run(window):
    import random
    from unittest.mock import patch
    from PySide6.QtWidgets import QDialog,QTableWidgetItem
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from ui.cloning_panel import CloningPanel
    from ui.cloning_primer_dialog import CloningPrimerDialog
    from ui.homology_options_dialog import HomologyOptionsDialog
    rng=random.Random(35135);dna=lambda n:''.join(rng.choice('ACGT') for _ in range(n))
    c=CoreEngine();c.set_sequence(Sequence(name='Generated design check',seq=dna(400),topology='circular'))
    panel=CloningPanel(c,parent=window);checks=[]
    try:
        g=panel._gibson;insert=dna(130);g._insert.text.setPlainText(insert);g._workflow.preview()
        assert g._workflow.assemble_button.isEnabled() and g._primer_details.isEnabled()
        product=g._workflow._product
        with patch.object(HomologyOptionsDialog,'exec',return_value=QDialog.Rejected):g._choose_primers()
        assert g._workflow._product is product
        captured=[]
        with patch.object(CloningPrimerDialog,'exec',new=lambda d:captured.append(d.evidence) or 0):g._inspect_designed(1)
        assert len(captured)==1 and captured[0]['template']==insert and captured[0]['strand']==-1
        assert captured[0]['full']==captured[0]['tail']+captured[0]['annealing']
        checks.append('Gibson draft-option cancellation preserves the product and designed-primer review retains exact tail and reverse template-binding evidence')
        with patch('ui.cloning_panel.QMessageBox.information') as message:g._add_primers()
        assert len(c.sequence.primers)==2 and 'Added 2 primers' in message.call_args.args[2]
        assert g._workflow._product is product and g._workflow._current_preview()
        c.undo();assert not c.sequence.primers and g._workflow._product is product and g._workflow._current_preview()
        c.sequence.seq='N'+c.seq_str[1:];c.emit('primers_changed',c.sequence.primers)
        assert g._workflow._product is None and not g._primer_details.isEnabled()
        checks.append('adding cloning primers is one Undo step, preserves a valid assembly and cannot mask changed DNA behind a primer event')
        from cloning.golden_gate_design import prepare_golden_gate
        gg=panel._gg;gg._input_mode.setCurrentIndex(1);gg._table.setRowCount(0)
        parts=[('Generated A','ACGTGACTCAGATCAGTCGATGCATCGTAGCTAGTCAGTCGATCGATGCTAGCTAGCTAGTCAGATCGATCGTAGCTAGC','AATG','GCTT'),('Generated B','GCTAGATCGATCGTAGCTAGTCAGATCGATGCTAGCTAGTCGATGCATGCTAGCATCGATCGTAGCTAGATCGATCGTAC','GCTT','AATG')]
        for name,seq,left,right in parts:
            gg._add_row();row=gg._table.rowCount()-1
            for col,value in enumerate((name,seq,left,right)):gg._table.setItem(row,col,QTableWidgetItem(value))
        gg._workflow.preview();assert gg._workflow.assemble_button.isEnabled() and gg._primer_details.isEnabled()
        captured=[]
        with patch.object(CloningPrimerDialog,'exec',new=lambda d:captured.append(d.evidence) or 0):gg._inspect_designed(3)
        assert captured[0]['template']==parts[1][1] and captured[0]['strand']==-1
        checks.append('Golden Gate designed primers expose the same validated tail and prepared-template review as homology assembly')
        return checks
    finally:panel.close();panel.deleteLater()
