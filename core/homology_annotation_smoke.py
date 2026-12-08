"""Packaged homology annotation orientation, primary sites and persistence."""
def run(window):
    import copy,random,tempfile
    from pathlib import Path
    from core.engine import CoreEngine
    from core.sequence import Sequence
    from core.features import Feature
    from core.primers import Primer,reverse_complement
    from ui.cloning_panel import CloningPanel
    from cloning.homology import plan_homology
    from smart_tools.translation_exceptions import translated_codons
    def dna(seed,n):
        rng=random.Random(seed);return ''.join(rng.choice('ACGT') for _ in range(n))
    def coding(s,f):return ''.join(reverse_complement(s.seq[a:b]) if f.strand<0 else s.seq[a:b] for a,b in f.parts or [[f.start,f.end]])
    text=dna(3801,400);v=Sequence(name='Generated homology vector',seq=text,features=[Feature(name='Vector marker',start=10,end=40)],primers=[Primer(name='Origin vector oligo',sequence=text[-10:]+text[:10],start=390,end=410)])
    text=dna(3802,160);p=Primer(name='Identical donor oligo',sequence='GGGG'+text[25:45],start=25,end=45)
    d=Sequence(name='Generated donor',seq=text,topology='linear',features=[Feature(name='Reverse joined donor CDS',type='CDS',start=30,end=140,strand=-1,parts=[[110,140],[30,60]])],primers=[p,copy.deepcopy(p)])
    c=CoreEngine();c.set_sequence(v);before=copy.deepcopy(v.to_dict());panel=CloningPanel(c,parent=window)
    try:
        for g in (panel._gibson,panel._in_fusion,panel._nebuilder):
            g._insert.text.setPlainText(d.seq);g._insert.name.setText(d.name);g._insert._source_sequence=d.clone();g._insert.source_changed.emit()
            g._insert.start.setValue(21);g._insert.end.setValue(150);g._insert.orientation.setCurrentIndex(1)
            g._lin_mode.setCurrentIndex(3);g._replace_start.setValue(101);g._replace_end.setValue(140);g._workflow.preview()
            product=g._workflow._product;assert product is not None,g._result.toPlainText()
            feature=next(f for f in product.features if f.name==d.features[0].name)
            assert feature.strand==1 and coding(product,feature)==coding(d,d.features[0])
            duplicates=[q for q in product.primers if q.name==p.name]
            assert len(duplicates)==2 and duplicates[0] is not duplicates[1] and all(q.sequence==p.sequence and q.strand==-1 for q in duplicates)
            assert len(product.primers)==(5 if hasattr(g,'gibson') else 3) and next(q for q in product.primers if q.name=='Origin vector oligo').end>len(product)
            if hasattr(g,'gibson'):assert [q.sequence for q in product.primers[-2:]]==[q.sequence for q in g._designed]
            assert 'Retained donor annotations: 1 features, 2 primers.' in product.comments
        assert v.to_dict()==before
        checks=['Gibson, In-Fusion and HiFi products preserve reversed joined coding DNA, duplicate donor oligos and retained origin-spanning vector primers']
        original=c.sequence.primers[0];edited=copy.deepcopy(original);edited.name='Edited source oligo';c.update_primer(original,edited)
        assert all(g._workflow._product is None for g in (panel._gibson,panel._in_fusion,panel._nebuilder))
        assert next(q for q in product.primers if q.name=='Origin vector oligo').name==original.name
        checks.append('editing a copied source primer invalidates homology annotation previews without altering the earlier product snapshot')
        raw=dna(3804,400);raw=raw[:10]+'ATGTGATAA'+raw[19:250]+'ATGTGATAA'+raw[259:]
        sec=Sequence(seq=raw,features=[Feature(name='Unchanged Sec',type='CDS',start=10,end=19,qualifiers={'transl_except':'(pos:14..16,aa:Sec)'}),Feature(name='Shifted Sec',type='CDS',start=250,end=259,qualifiers={'transl_except':'(pos:254..256,aa:Sec)'})])
        plan=plan_homology(sec,[('Generated insert',d.seq[:130])],100,140)
        assert ''.join(aa for aa,pos in translated_codons(plan.product,plan.product.features[0]))=='MU*'
        assert ''.join(aa for aa,pos in translated_codons(plan.product,plan.product.features[1]))=='MU*'
        assert plan.product.features[1].qualifiers['transl_except']=='(pos:344..346,aa:Sec)'
        checks.append('unchanged programmed translation exceptions remain valid while shifted exact codons are DNA-verified and remapped before translating')
        with tempfile.TemporaryDirectory() as folder:
            for extension in ('.gge','.gb'):
                writer=CoreEngine();writer.set_sequence(product.clone());writer.checkpoint_construct('Reviewed homology product');path=str(Path(folder)/('product'+extension));writer.save(path)
                reader=CoreEngine();reader.load_file(path)
                identity=lambda q:(q.name,q.sequence,q.start,q.end,q.strand)
                assert [identity(q) for q in reader.sequence.primers]==[identity(q) for q in product.primers]
                if extension=='.gge':assert reader.experiment_history==writer.experiment_history
            path=str(Path(folder)/'unbound.dna');writer=CoreEngine();writer.set_sequence(Sequence(seq='A'*80,primers=[Primer(name='Unbound reverse',sequence='CGTCGTCGTCGT',strand=-1)]));writer.save(path)
            reader=CoreEngine();reader.load_file(path);assert len(reader.sequence.primers)==1 and not reader.sequence.primers[0].is_bound
        checks.append('native and paired GenBank products retain duplicate primers on reopening, with the native linked history intact')
        return checks
    finally:panel.close();panel.deleteLater()
