"""Site evidence, explicit selection, asynchronous parameter guards and native provenance."""
import os,unittest,random,copy,time
from tempfile import TemporaryDirectory
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from core.sequence import Sequence
from core.primers import Primer,reverse_complement as rc
from core.primer_database import preview_library_annotation as preview
from core.compatibility import content_fingerprint


def fixture():
    rng=random.Random(13013);text=''.join(rng.choice('ACGT') for _ in range(240))
    return Sequence(name='Synthetic library binding',seq=text,topology='circular')


class LibraryHybridizationModel(unittest.TestCase):
    def test_tailed_both_strands_and_origin_sites_with_annealed_tm(self):
        from primer_design.tm_calculator import tm_nearest_neighbor
        s=fixture();entries=[dict(name='F',sequence='TTTTTT'+s.seq[20:44]),dict(name='R',sequence='AAAAAA'+rc(s.seq[100:124])),dict(name='Origin',sequence='CCCCCC'+s.seq[230:]+s.seq[:14])]
        result=preview(s,entries,mode='hybridization');sites={v['primer']['name']:v for v in result['sites']}
        self.assertEqual(len(sites),3);self.assertEqual(sites['F']['prefix'],'TTTTTT');self.assertEqual(sites['R']['primer']['strand'],-1)
        self.assertEqual(sites['R']['observed'],rc(s.seq[100:124]));self.assertEqual(sites['Origin']['primer']['end'],254)
        self.assertEqual(sites['F']['tm'],tm_nearest_neighbor(s.seq[20:44]));self.assertTrue(all(not v['checked'] for v in sites.values()))
        self.assertEqual(s.primers,[])
    def test_internal_mismatch_has_oligo_position_evidence_and_is_unchecked(self):
        s=fixture();oligo=list(s.seq[30:54]);oligo[15]='A' if oligo[15]!='A' else 'C';oligo=''.join(oligo)
        entry=dict(name='Mismatch',sequence='TTTTTT'+oligo)
        result=preview(s,[entry],mode='hybridization',allow_mismatch=True)
        site=next(v for v in result['sites'] if v['primer']['start']==30)
        self.assertEqual(site['mismatch_positions'],[22]);self.assertEqual(site['observed'],s.seq[30:54]);self.assertFalse(site['checked'])
        exact=preview(s,[entry],mode='hybridization');self.assertFalse(any(v['primer']['start']==30 and v['annealed_length']==24 for v in exact['sites']))
    def test_terminal_three_prime_mismatch_is_not_accepted_at_intended_site(self):
        s=fixture();oligo=s.seq[30:53]+('A' if s.seq[53]!='A' else 'C')
        sites=preview(s,[dict(name='terminal',sequence=oligo)],mode='hybridization',allow_mismatch=True)['sites']
        self.assertFalse(any(v['primer']['end']==54 and v['primer']['strand']==1 for v in sites))
    def test_unknown_tm_retained_without_filter_and_excluded_with_threshold(self):
        from unittest.mock import patch
        s=fixture();entry=dict(name='Unknown estimate',sequence=s.seq[30:54])
        hit=(30,54,1,24,None,'3prime',0)
        with patch('core.hybridization.binding_sites',return_value=(hit,)):
            result=preview(s,[entry],mode='hybridization');self.assertIsNone(result['sites'][0]['tm'])
            filtered=preview(s,[entry],mode='hybridization',min_tm=20);self.assertEqual(filtered['sites'],[]);self.assertIn('unavailable',filtered['omitted'][0]['reason'])
    def test_ambiguity_duplicates_and_short_oligos_are_explicit(self):
        s=fixture();oligo='TTTTTT'+s.seq[20:44];s.primers=[Primer(name='F',sequence=oligo,start=20,end=44,strand=1)]
        result=preview(s,[dict(name='F',sequence=oligo),dict(name='ambiguous',sequence='ACGTNACGT'),dict(name='short',sequence=s.seq[30:38])],mode='hybridization')
        self.assertEqual(result['duplicates'],1);self.assertEqual(len(result['omitted']),2);self.assertIn('Ambiguous',result['omitted'][0]['reason'])
    def test_limits_and_options_fail_without_partial_results(self):
        s=fixture();entry=dict(name='F',sequence=s.seq[20:44])
        for options in (dict(mode='bad'),dict(min_match=True),dict(min_tm=float('nan')),dict(min_tm=True),dict(allow_mismatch=1)):
            with self.assertRaises(ValueError):preview(s,[entry],**options)
        with self.assertRaisesRegex(ValueError,'30 primers'):preview(s,[entry]*31,mode='hybridization')
        with self.assertRaises(ValueError):preview(Sequence(seq='A'*200001),[entry],mode='hybridization')
    def test_no_tm_threshold_keeps_low_temperature_exact_sites(self):
        from core.hybridization import binding_sites
        hits=binding_sites('ATATATATCGCGCGCG','ATATATAT',False,8,None)
        self.assertTrue(hits);self.assertLess(hits[0][4],0)
    def test_reverse_mismatch_and_long_oligo_short_circular_reference(self):
        s=fixture();annealed=rc(s.seq[90:114]);modified=annealed[:15]+('A' if annealed[15]!='A' else 'C')+annealed[16:]
        result=preview(s,[dict(name='reverse mismatch',sequence='AAAAAA'+modified)],mode='hybridization',allow_mismatch=True)
        site=next(v for v in result['sites'] if v['primer']['start']==90 and v['primer']['strand']==-1)
        self.assertEqual(site['mismatch_positions'],[22]);self.assertEqual(site['observed'],annealed)
        tiny=Sequence(seq='ACGTCGATGCTAGCTA',topology='circular');oligo='T'*20+tiny.seq
        result=preview(tiny,[dict(name='long',sequence=oligo)],mode='hybridization');self.assertTrue(result['sites']);self.assertEqual(result['sites'][0]['annealed_length'],16)


class LibraryHybridizationUI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])
    def review(self):
        from core.engine import CoreEngine
        from ui.primer_site_review import PrimerSiteReview
        core=CoreEngine();core.set_sequence(fixture());entry=dict(name='Tailed primer',sequence='TTTTTT'+core.seq_str[20:44]);w=PrimerSiteReview(core,[entry]);w.mode.setCurrentIndex(1);w.fingerprint=content_fingerprint(core.sequence);self.addCleanup(w.reject)
        return core,entry,w
    def complete(self,core,entry,w):w.completed(preview(core.sequence,[entry],**w.options()))
    def test_evidence_unchecked_default_navigation_and_checked_apply_undo(self):
        from PySide6.QtCore import Qt
        core,entry,w=self.review();before=copy.deepcopy(core.sequence.to_dict());self.complete(core,entry,w)
        self.assertFalse(w.add.isEnabled());self.assertIn('TTTTTT',w.details.toPlainText());self.assertIn('Oriented reference',w.details.toPlainText());self.assertIn('24',w.table.item(0,5).text())
        positions=[];w.position_requested.connect(positions.append);w.show_site();self.assertEqual((positions[0].start,positions[0].end),(20,44))
        w.table.item(0,0).setCheckState(Qt.Checked);w.apply();self.assertEqual(core.sequence.primers[0].sequence,entry['sequence']);self.assertIn('primer_library_review',core.sequence.file_metadata)
        self.assertTrue(core.sequence.file_metadata['primer_library_review']['sites'][0]['checked'])
        core.undo();self.assertEqual(core.sequence.to_dict(),before);core.redo();self.assertEqual(core.sequence.file_metadata['primer_library_review']['sites'][0]['prefix'],'TTTTTT')
    def test_parameter_changes_cancel_job_clear_evidence_and_reject_old_result(self):
        core,entry,w=self.review();old=preview(core.sequence,[entry],**w.options());w.run();self.assertIsNotNone(w.job.process)
        w.min_match.setValue(18);self.assertIsNone(w.job.process);self.assertIsNone(w.result);w.completed(old);self.assertIsNone(w.result);self.assertFalse(w.add.isEnabled())
        w.fingerprint=content_fingerprint(core.sequence);self.complete(core,entry,w);self.assertIsNotNone(w.result);w.mismatch.setChecked(True);self.assertEqual(w.details.toPlainText(),'');self.assertEqual(w.table.rowCount(),0)
    def test_real_background_worker_with_hybrid_options(self):
        from PySide6.QtTest import QTest
        core,entry,w=self.review();w.show();w.run();start=time.monotonic();ticks=0
        while w.job.process is not None and time.monotonic()-start<20:QTest.qWait(30);ticks+=1
        self.assertIsNone(w.job.process);self.assertIsNotNone(w.result,w.status.text());self.assertEqual(w.result['sites'][0]['prefix'],'TTTTTT');self.assertGreater(ticks,0)
        self.assertEqual(core.sequence.primers,[])
    def test_native_save_and_recovery_preserve_review_snapshot(self):
        from core.recovery import decode_recovery
        from core.file_io.project import write_project,read_project
        core,entry,w=self.review();self.complete(core,entry,w);w.check_all(True);w.apply();expected=copy.deepcopy(core.sequence.file_metadata)
        with TemporaryDirectory() as folder:
            path=Path(folder)/'primer.gge';write_project(core.sequence,path,[]);self.assertEqual(read_project(path)[0].file_metadata,expected)
        recovered=decode_recovery(dict(format='govinde-recovery',version=1,kind='dna',payload=core.sequence.to_dict()));self.assertEqual(recovered.file_metadata,expected)
    def test_tm_filter_and_source_changes_guard_apply(self):
        core,entry,w=self.review();self.complete(core,entry,w);w.filter_tm.setChecked(True);self.assertIsNone(w.result)
        w.min_tm.setValue(100);w.fingerprint=content_fingerprint(core.sequence);self.complete(core,entry,w);self.assertEqual(w.table.rowCount(),0)
        w.filter_tm.setChecked(False);w.fingerprint=content_fingerprint(core.sequence);self.complete(core,entry,w);w.check_all(True);core.sequence.name='changed';w.apply();self.assertEqual(core.sequence.primers,[])
    def test_native_metadata_limit_failure_does_not_partially_annotate(self):
        from unittest.mock import patch
        core,entry,w=self.review();self.complete(core,entry,w);w.check_all(True);before=copy.deepcopy(core.sequence.to_dict())
        with patch('core.compatibility.validate_metadata',side_effect=ValueError('oversized archive')):w.apply()
        self.assertEqual(core.sequence.to_dict(),before);self.assertIn('native metadata limits',w.status.text());self.assertFalse(core._undo)


if __name__=='__main__':unittest.main()
