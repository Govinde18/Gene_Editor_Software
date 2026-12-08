"""Packaged curated-feature detection, coding order, review and format checks."""
def run(window):
    import sys,hashlib,copy,tempfile
    from pathlib import Path
    from Bio import SeqIO
    from PySide6.QtTest import QTest
    from PySide6.QtCore import Qt
    from core.common_features import default_library,published_library
    from core.feature_library import FeatureLibrary
    from core.sequence import Sequence,COMPLEMENT
    from core.primers import reverse_complement
    from core.cloning_annotations import transfer_segments
    from core.cloning_regions import region_dna,region_mapping
    from core.engine import CoreEngine
    from smart_tools.translation_exceptions import translated_codons
    from ui.cloning_preview import CloningPreview
    from cloning.homology import plan_homology
    library=default_library();assert len(library.templates)==102 and len(published_library().templates)==98
    templates=[t for t in library.templates if t['name'] in ('6xHis affinity tag','Thrombin cleavage site (pET)','sacB','Thrombin cleavage site (GST)')];assert len(templates)==4
    root=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[1]))
    for t in templates:
        q=t['qualifiers'];path=root/'third_party/common_features'/(q['source_accession']+'.gb');assert hashlib.sha256(path.read_bytes()).hexdigest()==q['source_sha256'];record=SeqIO.read(path,'genbank');a,b=map(int,q['source_region_1based'].split('..'));assert str(record.seq[a-1:b])==t['sequence']
    checks=['default feature catalogue has 102 independent templates including four additions checked against bundled public source bytes and exact annotated boundaries']
    def coding(s,f):
        text=''.join(s.seq[p] for aa,positions in translated_codons(s,f) for p in positions)
        return text.translate(COMPLEMENT) if f.strand<0 else text
    sources=[]
    for t in templates:
        for strand in (1,-1):
            text='T'*20+t['sequence']+'T'*20
            if strand<0:text=reverse_complement(text)
            s=Sequence(name='Generated detected source',seq=text[29:]+text[:29],topology='circular');f=next(f for f in FeatureLibrary([t]).detect(s) if f.strand==strand);s.features=[f]
            expected=tuple((len(s)-9+i if strand>0 else len(s)-9+len(t['sequence'])-1-i)%len(s) for i in range(len(t['sequence'])))
            assert tuple(p for aa,positions in translated_codons(s,f) for p in positions)==expected and coding(s,f)==t['sequence'];sources.append((s,t))
    checks.append('detected origin-spanning features retain every coding-base position on both strands, including tags and the full sacB CDS')
    source,template=next((s,t) for s,t in sources if t['name']=='6xHis affinity tag' and s.features[0].strand==-1);before=copy.deepcopy(source.to_dict());preview=CloningPreview(window,coordinate_input=False)
    preview.setWindowFlag(Qt.Window,True)
    try:
        preview.map.set_sequence(source);preview.sync_source();preview.resize(1100,700);preview.show();preview.views.setCurrentIndex(1);QTest.qWait(30);model=preview.viewer.sequence;canvas=preview.viewer.canvas();records,_,_=canvas._protein_records(('cds',id(model.features[0])))
        assert ''.join(aa for centre,aa,positions in records)=='HHHHHH' and preview.features.rowCount()==1
        preview.views.setCurrentIndex(0);QTest.qWait(20);draw=preview.map._draw_feature_arc;drawn=[]
        def draw_part(p,feature,*args):
            drawn.append((feature.start,feature.end));return draw(p,feature,*args)
        preview.map._draw_feature_arc=draw_part
        try:image=preview.map.grab()
        finally:preview.map._draw_feature_arc=draw
        # Long arcs can carry inline labels, so outside-label rectangles alone
        # are not evidence of whether a feature was drawn.
        drawn_bases={p%len(source) for a,b in drawn for p in range(a,a+((b-a)%len(source) or len(source)))}
        expected_bases={p for a,b in source.features[0].parts for p in range(a,b)}
        assert not image.isNull() and drawn_bases==expected_bases
        assert source.to_dict()==before,'preview inspection must not mutate the detected source'
    finally:preview.close();preview.deleteLater()
    checks.append('cloning Map and Sequence previews expose the detected reverse-origin tag and all six computed histidine residues without changing source DNA')
    with tempfile.TemporaryDirectory() as directory:
        for suffix in ('.gge','.dna','.gb'):
            path=str(Path(directory)/('detected'+suffix));writer=CoreEngine();writer.set_sequence(source.clone());writer.save(path);reader=CoreEngine();reader.load_file(path);f=reader.sequence.features[0]
            assert coding(reader.sequence,f)==template['sequence'] and f.qualifiers['source_sha256']==template['qualifiers']['source_sha256']
        from core.file_io.genbank_writer import write_additional
        path=str(Path(directory)/'detected.embl');write_additional(source,path,'embl');record=SeqIO.read(path,'embl');assert record.features and 'Current match:' in record.features[0].qualifiers['note'][0]
    assert source.to_dict()==before
    checks.append('GGE, DNA, GenBank and EMBL reopen detected annotations; exported multiline note layout stays readable and wrapped source-checksum identifiers retain their value')
    vector=Sequence(name='Generated backbone',seq='ACGTTGCAAGTCCTGA'*25,topology='circular');n=len(source);start=n-24;end=(n-9+len(template['sequence'])+14)%n
    prepared=Sequence(seq=region_dna(source.seq,start+1,end+1,True,True),topology='linear');transfer_segments(source,prepared,region_mapping(n,start+1,end+1,True,True));assert coding(prepared,prepared.features[0])==template['sequence']
    for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
        plan=plan_homology(vector,[('Detected donor',prepared.seq)],100,100,method=method);transfer_segments(prepared,plan.product,[(0,len(prepared),100,1)]);f=next(f for f in plan.product.features if f.name==template['name']);assert coding(plan.product,f)==template['sequence']
    assert source.to_dict()==before
    checks.append('detected reverse-origin coding DNA is retained after donor reversal and insertion into Gibson, In-Fusion and HiFi computational products')
    return checks
