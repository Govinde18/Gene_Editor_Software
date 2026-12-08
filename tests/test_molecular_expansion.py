"""Independent synthetic checks for preparation, edits and interpreted annotations."""
import json
import random
import tempfile
import unittest
from pathlib import Path
from Bio.Seq import Seq
from core.sequence import Sequence
from core.features import Feature
from core.chemistry import validate_chemistry,pcr_chemistry,ligation_status
from restriction.digest import find_sites,RestrictionDigestEngine
from cloning.pcr_workflows import overlap_extension,primer_pcr,mutation_proposal,silent_site_candidates
from cloning.tail_cloning import plan_tail_cloning
from smart_tools.translation_exceptions import translated_codons
from smart_tools.sequence_tracks import feature_translation_cells


def dna(seed,n):
    rng=random.Random(seed)
    return ''.join(rng.choice('ACGT') for _ in range(n))


class ChemistryTests(unittest.TestCase):
    def test_methylation_rules_and_unknown(self):
        seq='ACGATCTTCCCGGGAAGATC'
        self.assertEqual(len(find_sites(seq,'MboI',chemistry={'dam':'yes'})),0)
        self.assertEqual(len(find_sites(seq,'DpnI',chemistry={'dam':'no'})),0)
        self.assertEqual(len(find_sites(seq,'DpnI',chemistry={'dam':'yes'})),2)
        self.assertEqual(len(find_sites(seq,'MboI',chemistry={'dam':'no'})),2)
        self.assertEqual(len(find_sites(seq,'HpaII',chemistry={'cpg':'yes'})),0)
        self.assertEqual(len(find_sites(seq,'SmaI',chemistry={'cpg':'yes'})),0)
        self.assertEqual(len(find_sites(seq,'MboI')),2)

    def test_engine_uses_document_chemistry_and_preserves_total_length(self):
        from core.engine import CoreEngine
        core=CoreEngine();core.set_sequence(Sequence(seq='ACGATCAAGATCAA',topology='circular',chemistry={'dam':'yes'}))
        result=RestrictionDigestEngine(core).digest(['MboI'])
        self.assertEqual(result.n_cuts,0);self.assertEqual(sum(result.fragment_sizes),core.seq_len)
        explicit=RestrictionDigestEngine(None).digest(['MboI'],seq=core.seq_str,circular=True,chemistry={'dam':'no'})
        self.assertEqual(explicit.n_cuts,2)

    def test_persistence_edit_invalidation_and_undo(self):
        from core.engine import CoreEngine
        from core.commands import InsertCommand,DocumentCommand
        from core.file_io.project import write_project,read_project
        core=CoreEngine();core.set_sequence(Sequence(seq=dna(1,80),topology='linear'))
        state=validate_chemistry(dict(dam='yes',left_type='5prime',left_overhang='AATT',left_phosphate='yes'))
        core.do(DocumentCommand('chemistry','test preparation',lambda s:setattr(s,'chemistry',state)))
        with tempfile.TemporaryDirectory() as folder:
            p=str(Path(folder)/'sample.gge');write_project(core.sequence,p,[])
            loaded,_=read_project(p);self.assertEqual(loaded.chemistry,state)
        core.do(InsertCommand(10,'A'));self.assertEqual(core.sequence.chemistry['dam'],'unknown')
        core.undo();self.assertEqual(core.sequence.chemistry,state)
        core.undo();self.assertEqual(core.sequence.chemistry,{})

    def test_validation_and_reverse_end_identity(self):
        from core.sequence_orientation import orient_sequence
        for state in [dict(dam='maybe'),dict(left_type='blunt',left_overhang='A'),dict(right_type='3prime')]:
            with self.assertRaises(ValueError):validate_chemistry(state)
        v=Sequence(seq=dna(1,60),topology='linear',chemistry=validate_chemistry(dict(left_type='5prime',left_overhang='AATT',left_phosphate='yes',right_phosphate='no')))
        r=orient_sequence(v,'reverse_complement')
        self.assertEqual(r.chemistry['right_overhang'],'AATT');self.assertEqual(r.chemistry['right_phosphate'],'yes')
        self.assertEqual(orient_sequence(r,'reverse_complement').chemistry,v.chemistry)
        with self.assertRaises(ValueError):ligation_status('no','no')

    def test_catalogue_new_geometries_against_biopython(self):
        from Bio import Restriction
        from restriction.enzyme_db import ENZYME_DB
        self.assertGreaterEqual(len(ENZYME_DB),700)
        for name in ENZYME_DB:
            enzyme=getattr(Restriction,name,None)
            if enzyme is None:continue
            pattern=enzyme.site
            # Resolve IUPAC deterministically; compare concrete cut positions.
            from primer_design.advanced_analysis import BASES
            motif=''.join(BASES[c][0] for c in pattern)
            seq=dna(41,140)+motif+dna(42,140)
            for circular in (False,True):
                expected={(p-1)%len(seq) for p in enzyme.search(Seq(seq),linear=not circular)}
                actual={s.cut_top for s in find_sites(seq,name,circular)}
                self.assertEqual(actual,expected,name)
        self.assertNotIn('BcgI',ENZYME_DB)  # two cleavage pairs cannot use a single-pair model

    def test_custom_set_roundtrip_rejects_unknown_names(self):
        from restriction.custom_sets import load_set,save_set,validate_set
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'set.json';save_set(path,'My cutters',['EcoRI','BamHI','EcoRI'])
            self.assertEqual(load_set(path),('My cutters',['BamHI','EcoRI']))
        with self.assertRaises(ValueError):validate_set('set',['UnknownEnzyme'])


class TailCloningTests(unittest.TestCase):
    def test_ta_gc_geometry_and_phosphate_requirements(self):
        v=Sequence(seq=dna(1,200),topology='circular');ins=dna(2,70)
        for method,left,right in [('TA','T','A'),('GC','C','G')]:
            p,r=plan_tail_cloning(v,ins,90,method,vector_phosphate='yes',insert_phosphate='no')
            self.assertEqual(p.seq,v.seq[:90]+left+ins+right+v.seq[90:]);self.assertTrue(p.is_circular)
            self.assertIn('nicked',r)
        with self.assertRaises(ValueError):plan_tail_cloning(v,ins,90,vector_phosphate='no',insert_phosphate='no')
        self.assertEqual(v.seq,dna(1,200))

    def test_prepared_linear_core_and_feature_preservation(self):
        v=Sequence(seq=dna(1,200),topology='linear',features=[Feature(name='joined',start=10,end=150,parts=[[10,30],[120,150]])])
        p,_=plan_tail_cloning(v,dna(2,80),method='GC',prepared_vector=True)
        self.assertEqual(p.seq,v.seq+'C'+dna(2,80)+'G');self.assertEqual(p.features[0].parts,v.features[0].parts)
        with self.assertRaises(ValueError):plan_tail_cloning(v,dna(2,80))


class PCRToolTests(unittest.TestCase):
    def test_overlap_extension_conserves_unique_bases(self):
        one,overlap,two=dna(1,60),dna(2,20),dna(3,70)
        p,r=overlap_extension([('a',one+overlap),('b',overlap+two)])
        self.assertEqual(p.seq,one+overlap+two);self.assertEqual(p.chemistry,pcr_chemistry())
        with self.assertRaises(ValueError):overlap_extension([('a',one),('b',two)])
        with self.assertRaises(ValueError):overlap_extension([('a',one),('b',one)])

    def test_primer_pcr_tails_and_defined_mismatches(self):
        v=Sequence(name='synthetic',seq=dna(21,250),topology='linear')
        f=list(v.seq[20:45]);f[3]='A' if f[3]!='A' else 'C';f=''.join(f)
        reverse=str(Seq(v.seq[170:195]).reverse_complement())
        p,r=primer_pcr(v,'GGGG'+f,reverse,25,25,max_mismatches=1)
        self.assertEqual(p.seq,'GGGG'+f+v.seq[45:195]);self.assertIn('1 mismatch',r)
        with self.assertRaises(ValueError):primer_pcr(v,f,reverse,max_mismatches=0)
        self.assertEqual(v.seq,dna(21,250))

    def test_circular_primer_pair_wraps_once_and_ambiguous_sites_reject(self):
        v=Sequence(seq=dna(71,240),topology='circular')
        f=v.seq[180:205];r=str(Seq(v.seq[50:75]).reverse_complement())
        p,_=primer_pcr(v,f,r)
        self.assertEqual(p.seq,v.seq[180:]+v.seq[:75])
        repeated=Sequence(seq=dna(1,100)*2,topology='linear')
        with self.assertRaises(ValueError):primer_pcr(repeated,repeated.seq[:20],str(Seq(repeated.seq[70:90]).reverse_complement()))

    def test_defined_edit_primers_and_coordinate_guards(self):
        v=Sequence(seq=dna(1,180),topology='circular')
        p,r=mutation_proposal(v,80,83,'GGC')
        self.assertEqual(p.seq,v.seq[:80]+'GGC'+v.seq[83:]);self.assertIn('F: '+v.seq[60:80]+'GGC'+v.seq[83:103],r)
        self.assertEqual(v.seq,dna(1,180))
        with self.assertRaises(ValueError):mutation_proposal(v,0,3,'GGC')

    def test_silent_site_add_remove_preserves_all_annotated_proteins(self):
        v=Sequence(seq='ATGGAATTT'+'GCT'*6+'TAA',topology='linear')
        f=Feature(name='CDS',type='CDS',start=0,end=len(v));v.features=[f]
        before=str(Seq(v.seq).translate())
        candidates=silent_site_candidates(v,f,'EcoRI','Add')
        self.assertTrue(candidates)
        c=next(c for c in candidates if 'GAATTC' in c['sequence'])
        self.assertEqual(str(Seq(c['sequence']).translate()),before)
        mutant=v.clone();mutant.seq=c['sequence']
        removed=silent_site_candidates(mutant,mutant.features[0],'EcoRI','Remove')
        self.assertTrue(removed)
        for result in removed:self.assertEqual(str(Seq(result['sequence']).translate()),before)
        # Add a second reading frame and require every returned proposal to preserve it too.
        v.features.append(Feature(name='overlapping',type='CDS',start=1,end=len(v)-2))
        second=''.join(a for a,_ in translated_codons(v,v.features[1]))
        for c in silent_site_candidates(v,f,'EcoRI'):
            q=v.clone();q.seq=c['sequence']
            self.assertEqual(''.join(a for a,_ in translated_codons(q,q.features[1])),second)


class PrimerAnalysisTests(unittest.TestCase):
    def test_ambiguity_pool_and_true_thermodynamic_values(self):
        from primer_design.advanced_analysis import expand_oligo,analyze_oligos
        import primer3
        self.assertEqual(expand_oligo('ACGR'),['ACGA','ACGG'])
        seq='GCGCGCAAAAAGCGCGC'
        report=analyze_oligos(seq)
        ref=primer3.calc_hairpin(seq,mv_conc=50,dv_conc=1.5,dntp_conc=.2,dna_conc=500,temp_c=37)
        self.assertIn(f'{ref.dg/1000:.2f} kcal/mol',report)
        self.assertIn('2 variants',analyze_oligos('ACGTGCTAGCTAGCTAGCTR'))
        self.assertIn('full oligo',analyze_oligos('ACGT'*16))

    def test_degenerate_and_invalid_input_limits(self):
        from primer_design.advanced_analysis import expand_oligo,analyze_oligos
        for seq in ('NNNNN','ACGTZ'):
            with self.assertRaises(ValueError):expand_oligo(seq)
        with self.assertRaises(ValueError):analyze_oligos('ACGTNNNN','ACGTNNNN')


class AnnotationAndTranslationTests(unittest.TestCase):
    def test_curated_motifs_and_partial_reverse_match(self):
        from core.common_features import starter_library
        from core.feature_library import FeatureLibrary
        library=starter_library();self.assertEqual(len(library.templates),6)
        seq=Sequence(seq='CCC'+library.templates[0]['sequence']+'CCC',topology='linear')
        self.assertTrue(any(f.name.startswith('T7') for f in library.detect(seq)))
        template=dna(13,100);target='CCC'+str(Seq(template[10:90]).reverse_complement())+'TTT'
        custom=FeatureLibrary([dict(name='partial',sequence=template,type='CDS')])
        self.assertEqual(custom.detect(Sequence(seq=target,topology='linear')),[])
        hits=custom.detect(Sequence(seq=target,topology='linear'),similarity=True,min_coverage=.75)
        self.assertTrue(any(f.strand==-1 and f.type=='misc_feature' for f in hits))
        self.assertTrue(any(float(f.qualifiers['gge_match_coverage'])<1 for f in hits))

    def test_sec_pyl_and_reverse_codon_coordinates(self):
        f=Feature(type='CDS',start=0,end=12,qualifiers={'transl_except':['(pos:4..6,aa:Sec)','(pos:7..9,aa:Pyl)']})
        seq=Sequence(seq='ATGTGATAGTAA',features=[f])
        self.assertEqual(''.join(a for a,_ in translated_codons(seq,f)),'MUO*')
        rc=Sequence(seq=str(Seq(seq.seq).reverse_complement()),features=[Feature(type='CDS',start=0,end=12,strand=-1,qualifiers={'transl_except':['(pos:complement(7..9),aa:Sec)','(pos:complement(4..6),aa:Pyl)']})])
        self.assertEqual(''.join(a for a,_ in translated_codons(rc,rc.features[0])),'MUO*')

    def test_joined_slippage_matches_biopython_extract(self):
        from Bio.SeqFeature import SeqFeature,SimpleLocation,CompoundLocation
        seq=Sequence(seq='ATGAAACCCGGGTTTAA',features=[])
        parts=[[0,7],[6,17]]
        f=Feature(type='CDS',start=0,end=17,parts=parts,qualifiers={'ribosomal_slippage':''})
        seq.features=[f]
        expected=str(SeqFeature(CompoundLocation([SimpleLocation(a,b,strand=1) for a,b in parts])).extract(Seq(seq.seq)).translate())
        self.assertEqual(''.join(a for a,_ in translated_codons(seq,f)),expected)
        f.parts=[]
        with self.assertRaises(ValueError):translated_codons(seq,f)

    def test_bad_exception_fails_closed_and_edits_require_review(self):
        from core.engine import CoreEngine
        from core.commands import InsertCommand
        core=CoreEngine();core.set_sequence(Sequence(seq='ATGTGATAA',features=[Feature(type='CDS',start=0,end=9,qualifiers={'transl_except':'(pos:4..6,aa:Sec)'})]))
        self.assertEqual(''.join(a for a,_ in translated_codons(core.sequence,core.sequence.features[0])),'MU*')
        core.do(InsertCommand(0,'A'));warnings=[]
        self.assertEqual(feature_translation_cells(core.sequence,warnings=warnings),[]);self.assertTrue(warnings)
        core.undo();self.assertEqual(''.join(a for a,_ in translated_codons(core.sequence,core.sequence.features[0])),'MU*')


class MolecularUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def core(self):
        from core.engine import CoreEngine
        c=CoreEngine();c.set_sequence(Sequence(name='synthetic',seq=dna(1,180),topology='circular'));return c

    def test_chemistry_dialog_updates_with_undo_and_rejects_stale(self):
        from ui.molecular_tools import ChemistryDialog
        core=self.core();d=ChemistryDialog(core);self.addCleanup(d.close)
        d.fields['dam'].setCurrentText('yes');d.apply();self.assertEqual(core.sequence.chemistry['dam'],'yes')
        core.undo();self.assertEqual(core.sequence.chemistry,{})
        core.new_sequence('different','ACGT','linear');d.apply();self.assertEqual(core.sequence.chemistry,{})

    def test_mutation_product_review_and_invalidation(self):
        from ui.molecular_tools import MolecularToolsDialog
        core=self.core();d=MolecularToolsDialog(core,initial=2);self.addCleanup(d.close)
        product,report=mutation_proposal(core.sequence,80,83,'GGC')
        d.completed(dict(sequence=product.to_dict(),report=report))
        got=[];d.product_requested.connect(got.append);d.open_product()
        self.assertEqual(len(got),1);self.assertEqual(core.seq_str,dna(1,180))
        d.replacement.setText('AAA');self.assertFalse(d.open.isEnabled());self.assertIsNone(d.product)

    def test_feature_edit_roundtrip_exception_numbering_and_join(self):
        from ui.feature_panel import FeatureEditDialog
        f=Feature(type='CDS',start=0,end=20,parts=[[0,7],[6,20]],qualifiers={'ribosomal_slippage':'','gge_translation_number_start':'101'})
        d=FeatureEditDialog(f,seq_len=20);self.addCleanup(d.close)
        q=d.get_feature();self.assertEqual(q.parts,f.parts);self.assertEqual(q.qualifiers['gge_translation_number_start'],'101')
        d._exceptions.setPlainText('(pos:1..3,aa:Met)');q=d.get_feature()
        self.assertIn('transl_except',q.qualifiers)

    def test_partial_annotation_starts_unchecked(self):
        from ui.feature_library_dialog import FeatureLibraryDialog
        from PySide6.QtCore import Qt
        from core.feature_library import FeatureLibrary
        d=FeatureLibraryDialog(self.core(),FeatureLibrary());self.addCleanup(d.close)
        d.add_starter();self.assertEqual(len(d.library.templates),6)
        f=Feature(name='putative',start=1,end=30,qualifiers={'gge_match_identity':'.95','gge_match_coverage':'.8'})
        from core.compatibility import content_fingerprint
        d._detection_source=content_fingerprint(d.core.sequence)
        d.completed({'features':[f.to_dict()]})
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked)

    def test_gel_count_labels_do_not_trigger_repeated_digest_calculations(self):
        from ui.gel_panel import GelPanel
        from unittest.mock import patch
        core=self.core();panel=GelPanel(core);self.addCleanup(panel.close)
        with patch.object(panel,'_run') as run:
            panel._update_counts()
            self.assertFalse(run.called)


if __name__=='__main__':unittest.main()
