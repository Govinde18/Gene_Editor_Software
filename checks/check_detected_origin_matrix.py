"""Actual detector coding order and assembly-transfer matrix after origin repair."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio.Seq import Seq
from core.sequence import Sequence,COMPLEMENT
from core.primers import reverse_complement
from core.feature_library import FeatureLibrary
from core.cloning_annotations import transfer_segments
from cloning.homology import plan_homology
from smart_tools.translation_exceptions import translated_codons
from checks.curate_additional_common_features import curated_templates
cases=bases=proteins=transfers=0
for template in curated_templates():
    library=FeatureLibrary([template]);motif=template['sequence'];table=template['qualifiers'].get('transl_table',['1']);table=int(table[0] if isinstance(table,list) else table);expected=str(Seq(motif).translate(table=table))
    original='T'*20+motif+'T'*20;n=len(original)
    origins=range(n) if len(motif)<100 else sorted({0,1,2,19,20,21,22,n//2,n-22,n-21,n-20,n-19,n-2,n-1})
    for strand in (1,-1):
        text=original if strand==1 else reverse_complement(original)
        for cut in origins:
            source=Sequence(seq=text[cut:]+text[:cut],topology='circular');before=copy.deepcopy(source.to_dict());start=(20-cut)%n
            matches=[f for f in library.detect(source) if f.strand==strand and (f.start==start if not f.parts else any(a==start for a,b in f.parts))];assert len(matches)==1
            feature=matches[0];records=translated_codons(source,feature);positions=tuple(p for aa,indices in records for p in indices)
            expected_positions=tuple(((20+i if strand==1 else 20+len(motif)-1-i)-cut)%n for i in range(len(motif)))
            assert positions==expected_positions and ''.join(aa for aa,pos in records)==expected
            dna=''.join(source.seq[p] for p in positions);assert (dna.translate(COMPLEMENT) if strand<0 else dna)==motif
            assert source.to_dict()==before;cases+=1;bases+=len(positions);proteins+=1
            # Moving a circular source as circular DNA preserves origin joins.
            source.features=[feature]
            for reverse in (False,True):
                target=Sequence(seq=reverse_complement(source.seq) if reverse else source.seq,topology='circular');counts=transfer_segments(source,target,[(0,n,0,-1 if reverse else 1)]);assert counts['features']==1
                mapped=target.features[0];assert ''.join(aa for aa,pos in translated_codons(target,mapped))==expected;transfers+=1
report=dict(passed=True,detection_cases=cases,coding_base_comparisons=bases,protein_comparisons=proteins,circular_orientation_transfers=transfers,limits='Actual detector, four public templates, both strands, every origin for short tags and 14 origins for sacB. Every coding position, coding DNA and computed protein are checked. Circular direct/reverse annotation transfers are checked; intact donor crops and all three homology assembly methods are separately covered by source/native/packaged checks. No experimental prediction.')
Path('validation/preview-46-origin-matrix.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
