"""Map arcs cover exactly one reference interval without merging real extra parts."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from core.sequence import Sequence
from core.features import Feature
from ui.map_feature_geometry import map_features,original_feature
cases=wrapped=rejected=positions=0;n=97
for start in range(n):
    for length in (1,2,3,17,40,96,97):
        end=start+length
        for strand in (1,-1):
            parts=[[start,n],[0,end-n]] if end>n else []
            if strand<0:parts=parts[::-1]
            feature=Feature(name='Generated map arc',start=0 if parts else start,end=n if parts else end,strand=strand,parts=parts);source=Sequence(seq='A'*n,topology='circular',features=[feature]);before=copy.deepcopy(source.to_dict());arcs=map_features(source,True)
            assert len(arcs)==1 and original_feature(arcs[0]) is feature
            arc=arcs[0];size=(arc.end-arc.start)%n or n;observed={p%n for p in range(arc.start,arc.start+size)};expected={p%n for p in range(start,end)}
            assert observed==expected and size==length and source.to_dict()==before
            assert len(map_features(source,False))==(2 if parts else 1)
            positions+=len(expected);cases+=1
            if parts:
                wrapped+=1;feature.parts=parts[::-1];assert len(map_features(source,True))==2;rejected+=1
                feature.parts=parts+[parts[0]];assert len(map_features(source,True))==3;rejected+=1
                feature.parts=parts;feature.qualifiers={'ribosomal_slippage':''};assert len(map_features(source,True))==2;rejected+=1
report=dict(passed=True,valid_arcs=cases,wrapping_arcs=wrapped,reference_positions_compared=positions,unsafe_merges_rejected=rejected,limits='97 generated starts, seven arc lengths including one base and a whole circle, both strands. Confirms exact reference coverage, original identity, separate linear segments and unchanged source. Reversed coding-part order, repeated parts and explicit slippage are not merged. Native checks separately cover hit testing and rendering; this is display validation, not biological inference.')
Path('validation/preview-47-map-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
