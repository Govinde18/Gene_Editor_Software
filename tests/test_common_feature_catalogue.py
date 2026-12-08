"""Public provenance and novel codon-aware annotation, not reaction predictions."""
import os,copy,json,hashlib,random,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from Bio.Seq import Seq
from Bio.Data import CodonTable
from core.sequence import Sequence
from core.primers import reverse_complement
from core.feature_library import FeatureLibrary,template_from_feature
from core.common_features import default_library
from core.feature_protein import coding_reference

ROOT=Path(__file__).resolve().parents[1]

def recode(dna):
    table=CodonTable.unambiguous_dna_by_id[1].forward_table
    return ''.join(next((c for c,aa in table.items() if aa==table.get(dna[i:i+3]) and c!=dna[i:i+3]),dna[i:i+3]) for i in range(0,len(dna),3))

def reporter():
    return copy.deepcopy(next(t for t in default_library().templates if t['name']=='egfp'))

class CatalogueTests(unittest.TestCase):
    def test_expansion_rebuild_matches_public_bytes_and_all_curated_extracts(self):
        from checks.curate_vector_catalogue import expansion_templates,SPECS
        folder=ROOT/'third_party/common_features';receipts=json.loads((folder/'sources.json').read_text())
        for accession in SPECS:
            receipt=next(r for r in receipts if r['accession']==accession)
            self.assertEqual(receipt['sha256'],hashlib.sha256((folder/(accession+'.gb')).read_bytes()).hexdigest())
        lib=default_library();self.assertEqual(len(lib.templates),102)
        catalogue={(t['type'],t['sequence']) for t in lib.templates}
        for template in expansion_templates(folder):self.assertIn((template['type'],template['sequence']),catalogue)
        self.assertEqual(len(catalogue),len(lib.templates))
        self.assertTrue({'mCherry','NOS promoter','Hygromycin phosphotransferase','Myc epitope tag','Firefly luciferase (luc+)'}<={t['name'] for t in lib.templates})

    def test_every_new_template_roundtrips_both_strands_and_circular_origins(self):
        from checks.curate_vector_catalogue import expansion_templates
        for t in expansion_templates(ROOT/'third_party/common_features'):
            for strand in (1,-1):
                with self.subTest(name=t['name'],strand=strand):
                    text='C'*19+t['sequence']+'A'*23
                    if strand<0:text=reverse_complement(text)
                    text=text[30:]+text[:30];s=Sequence(seq=text,topology='circular')
                    hits=FeatureLibrary([t]).detect(s)
                    hit=next(f for f in hits if f.strand==strand)
                    self.assertEqual(template_from_feature(s,hit)['sequence'],t['sequence'])

    def test_exact_protein_recognizes_synonymous_dna_in_each_frame_and_strand(self):
        t=reporter();changed=recode(t['sequence']);lib=FeatureLibrary([t]);self.assertNotEqual(changed,t['sequence'])
        before=copy.deepcopy(lib.templates)
        for frame in range(3):
            for strand in (1,-1):
                text='C'*frame+changed+'AAAAAA'
                if strand<0:text=reverse_complement(text)
                s=Sequence(seq=text,topology='linear');self.assertEqual(lib.detect(s),[])
                f=next(f for f in lib.detect(s,protein=True) if f.strand==strand)
                self.assertEqual(f.qualifiers['gge_match_method'],'exact_protein');self.assertLess(float(f.qualifiers['gge_match_identity']),1)
                self.assertEqual(f.qualifiers['gge_match_protein_identity'],'1.000000');self.assertEqual(f.type,'CDS')
                self.assertEqual(template_from_feature(s,f)['sequence'],changed)
                s.features=[f];self.assertEqual(lib.detect(s,protein=True),[])
        self.assertEqual(lib.templates,before)

    def test_synonymous_circular_reverse_origin_preserves_coding_order(self):
        t=reporter();changed=recode(t['sequence'])
        for strand in (1,-1):
            text='C'*19+changed+'A'*23
            if strand<0:text=reverse_complement(text)
            s=Sequence(seq=text[40:]+text[:40],topology='circular')
            f=next(f for f in FeatureLibrary([t]).detect(s,protein=True) if f.strand==strand)
            self.assertTrue(f.parts);self.assertEqual(template_from_feature(s,f)['sequence'],changed)

    def test_stopless_fusion_does_not_invent_terminal_bases(self):
        t=reporter();changed=recode(t['sequence'])[:-3];s=Sequence(seq=changed+'GCCGCC',topology='linear')
        f=FeatureLibrary([t]).detect(s,protein=True)[0]
        self.assertEqual(f.end,len(changed));self.assertIn('terminal stop is absent',f.notes)
        self.assertLess(float(f.qualifiers['gge_match_coverage']),1)

    def test_partial_changed_ambiguous_or_exceptional_cds_is_not_exact_protein(self):
        t=reporter();changed=recode(t['sequence'])
        for text in [changed[:-30],changed[:90]+'NNN'+changed[93:],changed[:90]+'TAA'+changed[93:]]:
            self.assertEqual(FeatureLibrary([t]).detect(Sequence(seq=text,topology='linear'),protein=True),[])
        for key,value in [('codon_start',['2']),('transl_except',['(pos:4..6,aa:Sec)']),('ribosomal_slippage',['']),('translation',['INCONSISTENT']),('pseudo',[''])]:
            bad=copy.deepcopy(t);bad['qualifiers'][key]=value;self.assertIsNone(coding_reference(bad))

    def test_multiple_protein_copies_and_dna_priority(self):
        t=reporter();changed=recode(t['sequence']);lib=FeatureLibrary([t])
        s=Sequence(seq=changed+'C'*13+t['sequence']+'C'*17+changed,topology='linear')
        hits=lib.detect(s,protein=True);self.assertEqual(len(hits),3)
        self.assertEqual([f.qualifiers['gge_match_method'] for f in hits],['exact_protein','exact_dna','exact_protein'])

    def test_large_catalogue_similarity_finds_mutated_reporter_without_whole_matrix_budget_failure(self):
        t=reporter();rng=random.Random(761);text=''.join(rng.choice('ACGT') for _ in range(9000));dna=t['sequence']
        changed=dna[:240]+('C' if dna[240]!='C' else 'A')+dna[241:]
        s=Sequence(seq=text[:4000]+changed+text[4000:],topology='linear')
        hits=default_library().detect(s,similarity=True,min_identity=.95,min_coverage=.8)
        f=next(f for f in hits if f.name==t['name'] and f.strand==1)
        self.assertEqual((f.start,f.end),(4000,4000+len(dna)));self.assertEqual(f.type,'misc_feature')
        self.assertEqual(f.qualifiers.get('gge_match_search'),'seeded_candidate_windows')

    def test_real_vector_alternative_recommendations_avoid_duplicate_sites_and_flag_direction_disagreement(self):
        from Bio import SeqIO
        from core.feature_proposals import recommend_proposals
        r=SeqIO.read(ROOT/'third_party/common_features/L09137.2.gb','genbank');s=Sequence(seq=str(r.seq),topology='circular')
        hits=default_library().detect(s,protein=True);unchecked,notes=recommend_proposals(hits,{})
        recommended=[f for i,f in enumerate(hits) if i not in unchecked]
        primers=[f for f in recommended if f.type=='primer_bind' and f.start==464]
        self.assertEqual(len(primers),1)
        self.assertTrue(any('disagree on strand' in note for note in notes.values()))
        self.assertTrue(any(f.name=='pMB1 origin (pUC variant)' for f in recommended))
        self.assertEqual(len([f for f in recommended if f.type=='rep_origin']),1)

    def test_overlap_recommendations_keep_distinct_types_cds_and_separate_sites(self):
        from core.feature_proposals import recommend_proposals
        from core.features import Feature
        def f(name,a,b,kind='promoter',strand=1):return Feature(name=name,start=a,end=b,type=kind,strand=strand,qualifiers={'gge_match_method':'exact_dna','gge_match_identity':'1','gge_match_coverage':'1'})
        hits=[f('Long',10,60),f('Short',20,40),f('Separate',80,110),f('Coding',20,40,'CDS'),f('Binding',20,40,'protein_bind')]
        unchecked,notes=recommend_proposals(hits,{})
        self.assertEqual(unchecked,{1});self.assertEqual(set(notes),{0,1})
        hits[1].strand=-1;unchecked,notes=recommend_proposals(hits,{})
        self.assertEqual(unchecked,{0,1})

    def test_circular_overlap_recommendations_compare_parts_not_whole_reference_bounds(self):
        from core.feature_proposals import recommend_proposals
        from core.features import Feature
        q={'gge_match_method':'exact_dna','gge_match_identity':'1','gge_match_coverage':'1'}
        hits=[Feature(name='Origin site',type='rep_origin',start=0,end=100,parts=[[90,100],[0,10]],qualifiers=q),Feature(name='Middle',type='rep_origin',start=40,end=60,qualifiers=q),Feature(name='Nested origin',type='rep_origin',start=0,end=100,parts=[[95,100],[0,5]],qualifiers=q)]
        unchecked,notes=recommend_proposals(hits,{})
        self.assertEqual(unchecked,{2});self.assertNotIn(1,notes)

class CatalogueUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def dialog(self,lib=None,seq=None):
        from core.engine import CoreEngine
        from ui.feature_library_dialog import FeatureLibraryDialog
        c=CoreEngine();c.set_sequence(seq or Sequence(seq='ACGT'*100,topology='linear'))
        d=FeatureLibraryDialog(c,lib);self.addCleanup(d.deleteLater);self.addCleanup(d.reject);return d,c

    def test_library_filter_and_visible_check_scope_preserve_hidden_choices(self):
        from PySide6.QtCore import Qt
        d,c=self.dialog();d.template_filter.setText('mCherry')
        rows=[i for i in range(d.templates.rowCount()) if not d.templates.isRowHidden(i)]
        self.assertTrue(rows);self.assertLess(len(rows),d.templates.rowCount());d.check_templates(False)
        for i in range(d.templates.rowCount()):self.assertEqual(d.templates.item(i,0).checkState(),Qt.Unchecked if i in rows else Qt.Checked)
        d.template_filter.clear();d.template_type.setCurrentText('promoter')
        self.assertTrue(all(d.library.templates[i]['type']=='promoter' for i in range(d.templates.rowCount()) if not d.templates.isRowHidden(i)))

    def test_protein_evidence_review_is_checked_undoable_and_worker_receives_choice(self):
        from PySide6.QtCore import Qt
        t=reporter();lib=FeatureLibrary([t]);s=Sequence(seq=recode(t['sequence']),topology='linear');d,c=self.dialog(lib,s)
        with patch.object(d.job,'start') as start:d.detect()
        self.assertTrue(start.call_args.kwargs['protein'])
        d.completed({'features':[f.to_dict() for f in lib.detect(s,protein=True)]})
        self.assertEqual(d.matches.item(0,0).checkState(),Qt.Checked);self.assertIn('Protein 100%',d.matches.item(0,6).text())
        self.assertIn('Exact protein proposal',d.proposal_label.text());self.assertEqual(c.sequence.features,[])
        d.apply();self.assertEqual(len(c.sequence.features),1);c.undo();self.assertEqual(c.sequence.features,[])

    def test_background_worker_returns_exact_protein_and_library_load_refreshes_filters(self):
        from PySide6.QtTest import QTest
        t=reporter();lib=FeatureLibrary([t]);d,c=self.dialog(lib,Sequence(seq=recode(t['sequence']),topology='linear'))
        d.detect()
        for _ in range(300):
            if d.job.process is None:break
            QTest.qWait(30)
        self.assertEqual(len(d.results),1,d.status.text());self.assertEqual(d.results[0].qualifiers['gge_match_method'],'exact_protein')
        self.assertIn('1 templates loaded',d.path_label.text())

    def test_overlapping_alternatives_need_manual_choice_and_bulk_exact_respects_recommendations(self):
        from Bio import SeqIO
        from PySide6.QtCore import Qt
        r=SeqIO.read(ROOT/'third_party/common_features/L09137.2.gb','genbank');d,c=self.dialog(seq=Sequence(seq=str(r.seq),topology='circular'))
        with patch.object(d.job,'start'):d.detect()
        d.completed({'features':[f.to_dict() for f in d.library.detect(c.sequence,protein=True)]})
        self.assertTrue(d._alternative_rows)
        for i in d._alternative_rows:self.assertEqual(d.matches.item(i,0).checkState(),Qt.Unchecked)
        d.set_visible_checks(True)
        for i in d._alternative_rows:self.assertEqual(d.matches.item(i,0).checkState(),Qt.Unchecked)
        row=min(d._alternative_rows);d.matches.setCurrentCell(row,1);d.show_match(row)
        self.assertIn('overlap',d.proposal_details.toPlainText().lower())
        d.matches.item(row,0).setCheckState(Qt.Checked);self.assertEqual(d.matches.item(row,0).checkState(),Qt.Checked)

if __name__=='__main__':unittest.main()
