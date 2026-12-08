"""Generated circular donor arcs through homology planning and annotation transfer."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tests.test_circular_cloning_regions import circular_donor
from tests.test_homology_annotations import vector,dna,coding,binding
from core.sequence import Sequence
from core.cloning_regions import region_dna,region_mapping
from core.cloning_annotations import transfer_segments
from core.primers import reverse_complement
from cloning.homology import plan_homology
from smart_tools.translation_exceptions import translated_codons
cases=features=primers=proteins=0
for seed in range(3):
    source=circular_donor();source.seq=dna(40100+seed,400)
    for p in source.primers:
        text=(source.seq*2)[p.start:p.end];p.sequence=p.sequence[:4]+(reverse_complement(text) if p.strand<0 else text)
    for method in ('Gibson','In-Fusion','NEBuilder HiFi'):
        for reverse in (False,True):
            for start,end in ((351,60),(331,80),(301,100),(341,90)):
                for preparation in ('Opened vector','PCR amplify vector'):
                    v=vector();before=[copy.deepcopy(s.to_dict()) for s in (v,source)]
                    prepared=Sequence(name=source.name,seq=region_dna(source.seq,start,end,True,reverse),topology='linear')
                    counts=transfer_segments(source,prepared,region_mapping(400,start,end,True,reverse))
                    assert counts['features']==(3 if end>=100 else 2) and counts['primers']==(3 if end>=70 else 2)
                    plan=plan_homology(v,[(prepared.name,prepared.seq)],100,140,method=method,preparation=preparation)
                    product=plan.product;counts=transfer_segments(prepared,product,[(0,len(prepared),100,1)])
                    assert product.seq==v.seq[:100]+prepared.seq+v.seq[140:]
                    features+=counts['features'];primers+=counts['primers']
                    for f in source.features[:len(prepared.features)]:
                        mapped=next(q for q in product.features if q.name==f.name)
                        assert coding(source,f)==coding(product,mapped)
                        if f.type=='CDS':
                            assert [aa for aa,pos in translated_codons(source,f)]==[aa for aa,pos in translated_codons(product,mapped)];proteins+=1
                    for p in source.primers[:len(prepared.primers)]:
                        mapped=next(q for q in product.primers if q.name==p.name)
                        assert p.sequence==mapped.sequence and binding(source,p)==binding(product,mapped)
                    assert [s.to_dict() for s in (v,source)]==before
                    cases+=1
report=dict(passed=True,plans=cases,retained_features=features,retained_primers=primers,protein_comparisons=proteins,limits='Three generated donor DNAs, four origin arcs, both orientations, three homology methods and opened/PCR vector preparation. Checks sequence consistency, coding order and recorded binding DNA; it does not predict yield or experimental specificity.')
Path('validation/preview-40-circular-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
