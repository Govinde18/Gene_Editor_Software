"""Validate the proposed reverse-origin coding-part repair without changing sources."""
import sys,json,copy
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio.Seq import Seq
from core.sequence import Sequence
from core.primers import reverse_complement
from core.feature_library import FeatureLibrary
from smart_tools.translation_exceptions import translated_codons
from checks.curate_additional_common_features import curated_templates
cases=before_mismatches=order_mismatches=repairs=0
for template in curated_templates():
    library=FeatureLibrary([template]);motif=template['sequence'];table=template['qualifiers'].get('transl_table',['1']);table=int(table[0] if isinstance(table,list) else table);expected=str(Seq(motif).translate(table=table))
    original='T'*20+motif+'T'*20;n=len(original)
    origins=range(n) if len(motif)<100 else sorted({0,1,2,19,20,21,22,n//2,n-22,n-21,n-20,n-19,n-2,n-1})
    for strand in (1,-1):
        text=original if strand==1 else reverse_complement(original)
        for cut in origins:
            source=Sequence(seq=text[cut:]+text[:cut],topology='circular');before=copy.deepcopy(source.to_dict());start=(20-cut)%n
            matches=[f for f in library.detect(source) if f.strand==strand and (f.start==start if not f.parts else any(a==start for a,b in f.parts))]
            assert len(matches)==1,(template['name'],strand,cut)
            feature=matches[0];protein=''.join(aa for aa,pos in translated_codons(source,feature));before_mismatches+=protein!=expected
            expected_positions=tuple(((20+i if strand==1 else 20+len(motif)-1-i)-cut)%n for i in range(len(motif)))
            order_mismatches+=tuple(p for aa,positions in translated_codons(source,feature) for p in positions)!=expected_positions
            proposed=feature.copy(parts=feature.parts[::-1]) if strand<0 and feature.parts else feature.copy()
            repairs+=bool(strand<0 and feature.parts)
            assert ''.join(aa for aa,pos in translated_codons(source,proposed))==expected,(template['name'],strand,cut)
            assert tuple(p for aa,positions in translated_codons(source,proposed) for p in positions)==expected_positions
            assert source.to_dict()==before;cases+=1
report=dict(passed=True,status='proposed repair only; shipping detector unchanged',cases=cases,current_detector_protein_mismatches=before_mismatches,current_detector_coding_order_mismatches=order_mismatches,reverse_origin_repairs=repairs,limits='Four public candidate templates, both strands, every origin for short tags and 14 representative origins for sacB. Checks every coding-base position as well as computed protein. Repairs are applied only to independent in-memory feature copies. Cloning transfer, UI, saved files and the shipping detector still need integration checks.')
Path('validation/detected-origin-prototype-results.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report,indent=2))
