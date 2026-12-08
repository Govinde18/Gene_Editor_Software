"""Historical repair proposals across all short-template origins and public CDS cases."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.common_features import default_library
from core.feature_library import FeatureLibrary
from core.sequence import Sequence
from core.primers import reverse_complement
from core.engine import CoreEngine
from core.detected_feature_repair import review_coding_orders,apply_coding_orders
from smart_tools.translation_exceptions import translated_codons
library=default_library();templates=[t for t in library.templates if t['name'] in ('6xHis affinity tag','Thrombin cleavage site (pET)','sacB','Thrombin cleavage site (GST)')]
templates.append(dict(name='Periodic His',type='CDS',sequence='CAT'*6,qualifiers={'translation':'HHHHHH'}))
cases=repairs=unchanged=protein_unchanged=bases=0
for template in templates:
    lib=FeatureLibrary([template]);motif=template['sequence'];original='T'*20+motif+'T'*20;n=len(original)
    origins=range(n) if len(motif)<100 else sorted({0,1,2,19,20,21,22,n//2,n-22,n-21,n-20,n-19,n-2,n-1})
    for strand in (1,-1):
        text=original if strand>0 else reverse_complement(original)
        for cut in origins:
            source=Sequence(name='Generated repair matrix',seq=text[cut:]+text[:cut],topology='circular');start=(20-cut)%n
            f=next(f for f in lib.detect(source) if f.strand==strand and (f.start==start if not f.parts else any(a==start for a,b in f.parts)))
            expected_records=translated_codons(source,f);expected_positions=tuple(p for aa,positions in expected_records for p in positions);expected_protein=''.join(aa for aa,pos in expected_records)
            historical=bool(strand<0 and len(f.parts)==2)
            if historical:f.parts=f.parts[::-1]
            source.features=[f];before=copy.deepcopy(source.to_dict());core=CoreEngine();core.set_sequence(source);review=review_coding_orders(source,lib);assert len(review.proposals)==int(historical)
            if historical:
                proposal=review.proposals[0];protein_unchanged+=proposal.protein_before==proposal.protein_after;apply_coding_orders(core,review,[0]);after=copy.deepcopy(source.to_dict());assert source.seq==before['seq'];core.undo();assert source.to_dict()==before;core.redo();assert source.to_dict()==after;repairs+=1
            else:assert source.to_dict()==before;unchanged+=1
            records=translated_codons(source,source.features[0]);assert tuple(p for aa,positions in records for p in positions)==expected_positions and ''.join(aa for aa,pos in records)==expected_protein
            cases+=1;bases+=len(expected_positions)
report=dict(passed=True,documents=cases,explicit_repairs=repairs,unchanged_documents=unchanged,unchanged_protein_repairs=protein_unchanged,coding_positions_compared=bases,limits='Four public templates plus a periodic synthetic control, both strands, all short-template origins and 14 sacB origins. Only historical exact negative-origin detections are proposed; other documents stay unchanged. Every final codon position and protein are compared, and each Apply is checked through exact Undo/redo. Does not validate experimental biology.')
Path('validation/preview-48-repair-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
