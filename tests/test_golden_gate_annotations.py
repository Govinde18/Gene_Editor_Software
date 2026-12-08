"""Coordinate-backed annotation transfer through Golden Gate cuts and ordering."""
import copy,unittest
from core.sequence import Sequence
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.cloning_annotations import transfer_interval,transfer_golden_gate
from cloning.golden_gate import GoldenGateAssembly,TYPE_IIS_ENZYMES
from cloning.golden_gate_design import prepare_golden_gate
from tests.test_expanded_cloning import dna

def coding(sequence,feature):
    parts=feature.parts or [[feature.start,feature.end]]
    return ''.join(reverse_complement(sequence.seq[a:b]) if feature.strand<0 else sequence.seq[a:b] for a,b in parts)

def annotated(name,text):
    return Sequence(name=name,seq=text,topology='linear',features=[Feature(name=name+' coding',type='CDS',start=10,end=40,strand=-1,parts=[[25,40],[10,20]],color='#445566',qualifiers={'citation':'Generated test'})],primers=[Primer(name=name+' oligo',sequence='GGGG'+text[12:32],start=12,end=32)])

class GoldenGateAnnotationTests(unittest.TestCase):
    def test_all_enzymes_and_both_pcr_conventions_preserve_coding_dna_and_oligos(self):
        for enzyme,info in TYPE_IIS_ENZYMES.items():
            width=info['overhang'];a,b=('AAT','GCT') if width==3 else ('AATG','GCTT')
            for terminal in (False,True):
                with self.subTest(enzyme=enzyme,terminal=terminal):
                    texts=[dna(11,70),dna(12,85)]
                    if terminal:texts=[a+texts[0]+b,b+texts[1]+a]
                    sources=[annotated('A',texts[0]),annotated('B',texts[1])];before=copy.deepcopy([s.to_dict() for s in sources])
                    prepared,_,_=prepare_golden_gate([('A',texts[0],a,b),('B',texts[1],b,a)],enzyme,terminal_overhangs=terminal)
                    result=GoldenGateAssembly(enzyme).simulate(prepared);self.assertTrue(result.success,result.issues);product=result.to_sequence()
                    counts=transfer_golden_gate(result,product,sources,pcr=True,terminal_overhangs=terminal)
                    self.assertEqual((counts['features'],counts['primers']),(2,2))
                    for source in sources:
                        feature=next(f for f in product.features if f.name==source.features[0].name)
                        self.assertEqual(coding(product,feature),coding(source,source.features[0]));self.assertEqual(feature.color,'#445566')
                        primer=next(p for p in product.primers if p.name==source.primers[0].name)
                        self.assertEqual(primer.sequence,source.primers[0].sequence);self.assertEqual(product.seq[primer.start:primer.end],source.seq[12:32])
                    self.assertEqual([s.to_dict() for s in sources],before)

    def test_prepared_cuts_omit_partial_records_and_keep_retained_annotations(self):
        prepared,_,_=prepare_golden_gate([('A',dna(11,70),'AATG','GCTT'),('B',dna(12,85),'GCTT','AATG')])
        result=GoldenGateAssembly().simulate(prepared);sources=[]
        for index,(_,text) in enumerate(prepared):
            cut=next(s.position for s in result.fragments[index].cut_sites if s.strand==1)
            source=Sequence(name='Source',seq=text,topology='linear',features=[Feature(name='Kept '+str(index),start=cut+5,end=cut+35),Feature(name='Cut feature',start=cut-2,end=cut+3)],primers=[Primer(name='Kept oligo '+str(index),sequence=text[cut+6:cut+26],start=cut+6,end=cut+26)])
            sources.append(source)
        product=result.to_sequence();counts=transfer_golden_gate(result,product,sources)
        self.assertEqual(counts,dict(features=2,primers=2,omitted=2,translation_review=0));self.assertFalse(any(f.name=='Cut feature' for f in product.features))
        for source in sources:
            feature=next(f for f in product.features if f.name==source.features[0].name)
            self.assertEqual(coding(product,feature),coding(source,source.features[0]))

    def test_linear_reordering_keeps_duplicate_names_attached_to_their_input_row(self):
        a,b,c='AATG','GCTT','CGCT';one=a+dna(8,70)+b;two=b+dna(9,75)+c
        prepared,_,_=prepare_golden_gate([('same',one,a,b),('same',two,b,c)],terminal_overhangs=True)
        result=GoldenGateAssembly().simulate(prepared[::-1],circular=False);self.assertTrue(result.success,result.issues)
        self.assertEqual([f.source_index for f in result.fragments],[1,0])
        sources=[annotated('Second',two),annotated('First',one)];product=result.to_sequence(circular=False)
        transfer_golden_gate(result,product,sources,pcr=True,terminal_overhangs=True)
        for source in sources:
            feature=next(f for f in product.features if f.name==source.features[0].name)
            self.assertEqual(coding(product,feature),coding(source,source.features[0]))

    def test_circular_boundary_splits_reverse_coding_parts_in_coding_order(self):
        source=Sequence(seq='ACGTTGCAAGTC',topology='linear',features=[Feature(name='Across origin',type='CDS',start=0,end=12,strand=-1)],primers=[Primer(name='Origin oligo',sequence='GGGG'+reverse_complement('ACGTTGCAAGTC'),start=0,end=12,strand=-1)])
        target=Sequence(seq=source.seq[6:]+'GGGG'+source.seq[:6],topology='circular')
        counts=transfer_interval(source,target,0,12,10);self.assertEqual(counts['features'],1)
        self.assertEqual(target.features[0].parts,[[0,6],[10,16]])
        self.assertEqual(coding(target,target.features[0]),coding(source,source.features[0]))
        self.assertEqual((target.primers[0].start,target.primers[0].end),(10,22));self.assertEqual(target.primers[0].sequence,source.primers[0].sequence)

    def test_exception_coordinates_are_verified_and_mismatched_dna_cannot_mutate_target(self):
        source=Sequence(seq='ATGTGATAA',features=[Feature(name='Sec',type='CDS',start=0,end=9,qualifiers={'transl_except':'(pos:4..6,aa:Sec)'})])
        target=Sequence(seq='CCC'+source.seq,topology='linear');counts=transfer_interval(source,target,0,9,3)
        self.assertEqual(counts['translation_review'],0)
        from smart_tools.translation_exceptions import translated_codons
        self.assertEqual(''.join(aa for aa,pos in translated_codons(target,target.features[0])),'MU*')
        self.assertEqual(target.features[0].qualifiers['transl_except'],'(pos:7..9,aa:Sec)')
        before=copy.deepcopy(target.to_dict())
        with self.assertRaisesRegex(ValueError,'does not match'):transfer_interval(source,target,0,9,0)
        self.assertEqual(target.to_dict(),before)

    def test_single_fragment_terminal_overlap_does_not_duplicate_an_annotation(self):
        text='AATG'+dna(11,70)+'AATG';prepared,_,_=prepare_golden_gate([('A',text,'AATG','AATG')],terminal_overhangs=True)
        result=GoldenGateAssembly().simulate(prepared);self.assertTrue(result.success,result.issues);product=result.to_sequence()
        source=Sequence(seq=text,features=[Feature(name='Full repeated ends',start=0,end=len(text)),Feature(name='Inside',start=8,end=25)])
        counts=transfer_golden_gate(result,product,[source],pcr=True,terminal_overhangs=True)
        self.assertEqual((counts['features'],counts['omitted']),(1,1));self.assertEqual(product.features[-1].name,'Inside')

    def test_changed_product_and_invalid_row_identity_cannot_accept_annotations(self):
        text=dna(11,70);prepared,_,_=prepare_golden_gate([('A',text,'AATG','AATG')]);result=GoldenGateAssembly().simulate(prepared);source=annotated('A',text)
        product=result.to_sequence();product.seq='N'+product.seq[1:];before=copy.deepcopy(product.to_dict())
        with self.assertRaisesRegex(ValueError,'unchanged'):transfer_golden_gate(result,product,[source],pcr=True)
        self.assertEqual(product.to_dict(),before)
        product=result.to_sequence();result.fragments[0].source_index=-1
        with self.assertRaisesRegex(ValueError,'identities'):transfer_golden_gate(result,product,[source],pcr=True)

    def test_native_sidecar_merge_preserves_duplicate_records_without_doubling_embedded_copies(self):
        import tempfile
        from pathlib import Path
        from core.cloning_annotations import load_cloning_source
        from core.file_io.project import write_project
        from core.primers import save_primers
        source=annotated('Source',dna(11,80));primer=source.primers[0]
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'source.gge');write_project(source,path,[])
            save_primers(path,[copy.deepcopy(primer),copy.deepcopy(primer)])
            imported=load_cloning_source(path)
            self.assertEqual(len(imported.primers),2);self.assertIsNot(imported.primers[0],imported.primers[1])
            self.assertEqual(len(source.primers),1)

    def test_genbank_primer_sidecar_is_available_to_cloning_file_import(self):
        import tempfile
        from pathlib import Path
        from core.cloning_annotations import load_cloning_source
        from core.engine import CoreEngine
        source=annotated('Source',dna(11,80))
        with tempfile.TemporaryDirectory() as folder:
            path=str(Path(folder)/'source.gb');writer=CoreEngine();writer.set_sequence(source);writer.save(path)
            imported=load_cloning_source(path)
            self.assertEqual(len(imported.features),1);self.assertEqual(len(imported.primers),1)
            self.assertEqual(imported.primers[0].sequence,source.primers[0].sequence)

if __name__=='__main__':unittest.main()
