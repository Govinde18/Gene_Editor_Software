"""Packaged circular donor input and annotation consistency checks."""
def run(window):
    import random,copy
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer,reverse_complement
    from core.engine import CoreEngine
    from ui.cloning_panel import CloningPanel
    from ui.sequence_viewer import SequenceViewer
    from core.cloning_regions import region_dna
    rng=random.Random(4007);text=''.join(rng.choice('ACGT') for _ in range(400))
    source=Sequence(name='Circular donor',seq=text,features=[Feature(name='Origin CDS',type='CDS',start=0,end=400,parts=[[370,400],[0,30]])],primers=[Primer(name='Origin oligo',sequence='GGGG'+text[390:]+text[:15],start=390,end=415)])
    c=CoreEngine();c.set_sequence(Sequence(name='Vector',seq=''.join(rng.choice('ACGT') for _ in range(400))))
    panel=CloningPanel(c,parent=window);viewer=SequenceViewer(parent=window);before=copy.deepcopy(source.to_dict())
    try:
        for g in (panel._gibson,panel._in_fusion,panel._nebuilder):
            g._insert.text.setPlainText(text);g._insert._source_sequence=source.clone();g._insert.source_changed.emit();g._insert.start.setValue(351);g._insert.end.setValue(60)
            for reverse in (False,True):
                g._insert.orientation.setCurrentIndex(int(reverse));g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);g._workflow.preview()
                product=g._workflow._product;assert product is not None,g._result.toPlainText()
                assert product.seq==c.seq_str[:100]+region_dna(text,351,60,True,reverse)+c.seq_str[140:]
                f=next(f for f in product.features if f.name=='Origin CDS')
                coding=''.join(reverse_complement(product.seq[a:b]) if f.strand<0 else product.seq[a:b] for a,b in f.parts)
                assert coding==text[370:]+text[:30]
                p=next(p for p in product.primers if p.name=='Origin oligo');binding=product.seq[p.start:p.end]
                assert (reverse_complement(binding) if p.strand<0 else binding)==text[390:]+text[:15] and p.sequence==source.primers[0].sequence
        checks=['Gibson, In-Fusion and HiFi retain circular-origin donor coding DNA and ordered primers in either orientation']
        g=panel._gibson;viewer.set_sequence(source);viewer.canvas()._select_parts([(350,400),(0,60)]);g._insert._get_viewer=lambda:viewer;g._insert._use_selection()
        assert g._insert.sequence()==text[350:]+text[:60] and g._insert._source_sequence is not source
        assert len(g._inserts.prepared_sources()[0][0].primers)==1
        checks.append('Use selection retains an independent annotated circular source snapshot and one origin-spanning arc')
        g._insert._source_sequence=None
        g._insert.source_changed.emit()
        try:g._inserts.fragments()
        except ValueError as error:assert 'circular source' in str(error)
        else:raise AssertionError('Pasted/linear DNA must not silently wrap')
        assert source.to_dict()==before
        checks.append('a detached or linear source cannot silently turn a reversed interval into circular DNA')
        return checks
    finally:panel.close();panel.deleteLater();viewer.close();viewer.deleteLater()
