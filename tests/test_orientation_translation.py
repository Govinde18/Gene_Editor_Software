"""Whole-DNA re-expression retains declared programmed translations or fails atomically."""
import os,copy,random,tempfile,unittest
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
from PySide6.QtWidgets import QApplication,QDialog
from PySide6.QtCore import QCoreApplication,QEvent,Qt
from unittest.mock import patch
from core.sequence import Sequence,COMPLEMENT
from core.features import Feature
from core.primers import Primer,reverse_complement
from core.engine import CoreEngine
from core.sequence_orientation import orient_sequence
from core.cloning_translation import ordered_codon_location
from smart_tools.translation_exceptions import translated_codons,exception_map

def fixture(kind='simple',strand=1,seed=4301):
    rng=random.Random(seed);text=[rng.choice('ACGT') for _ in range(80)]
    parts={'simple':[[10,40]],'origin':[[75,80],[0,7]],'spliced':[[10,14],[30,38]],'repeat':[[10,24],[23,40]]}[kind]
    parts=parts if strand==1 else parts[::-1];positions=[p for a,b in parts for p in (range(a,b) if strand==1 else range(b-1,a-1,-1))]
    codon=next(tuple(positions[i:i+3]) for i in range(0,len(positions)-2,3) if len(set(positions[i:i+3]))<3) if kind=='repeat' else tuple(positions[3:6])
    amino='OTHER' if kind=='repeat' else 'Sec'
    if kind!='repeat':
        for p,base in zip(codon,'TGA' if strand==1 else 'ACT'):text[p]=base
    q={'transl_except':f'(pos:{ordered_codon_location(codon,strand,80,True)},aa:{amino})'}
    if kind=='repeat':q['ribosomal_slippage']=''
    f=Feature(name=f'{kind} coding',type='CDS',start=min(a for a,b in parts),end=max(b for a,b in parts),strand=strand,parts=parts,qualifiers=q,notes='Historical coordinates stay verbatim')
    source=Sequence(name='Generated orientation',seq=''.join(text),topology='circular',features=[f])
    source.primers=[Primer(name='Origin oligo',sequence=source.seq[-6:]+source.seq[:6],start=74,end=86),Primer(name='Reverse oligo',sequence=reverse_complement(source.seq[30:50]),start=30,end=50,strand=-1),Primer(name='Unbound oligo',sequence='GGGGGGGGG')]
    source.dna_colors=[dict(start=5,end=17,strand=1,color='#e04466')]
    return source

def coding(sequence,feature):
    return ''.join(sequence.seq[a:b] if feature.strand==1 else reverse_complement(sequence.seq[a:b]) for a,b in feature.parts or [[feature.start,feature.end]])

class OrientationTranslationTests(unittest.TestCase):
    def test_repeated_exception_positions_roundtrip_without_collapsing_bases(self):
        self.assertEqual(ordered_codon_location((22,23,23),1,80),'join(23..24,24)')
        self.assertEqual(ordered_codon_location((24,23,23),-1,80),'join(complement(24..25),complement(24))')
        for strand in (-1,1):
            source=fixture('repeat',strand);old=exception_map(source.features[0],80,True);self.assertTrue(any(len(set(p))<3 for p in old))
            result=orient_sequence(source,'reverse_complement');self.assertEqual([aa for aa,pos in translated_codons(source,source.features[0])],[aa for aa,pos in translated_codons(result,result.features[0])])
    def test_layout_whitespace_inside_wrapped_exception_tokens_does_not_change_positions(self):
        source=fixture('repeat',-1);original=exception_map(source.features[0],80,True);value=source.features[0].qualifiers['transl_except'];source.features[0].qualifiers['transl_except']=value.replace('complement','comple\n ment').replace('aa:OTHER','aa :OT\n HER')
        self.assertEqual(exception_map(source.features[0],80,True),original)
    def test_every_origin_and_both_strands_preserve_full_coding_dna_and_protein(self):
        for kind in ('simple','origin','spliced','repeat'):
            for strand in (-1,1):
                source=fixture(kind,strand);before=copy.deepcopy(source.to_dict());expected=[aa for aa,pos in translated_codons(source,source.features[0])]
                for origin in range(80):
                    result=orient_sequence(source,'rotate_origin',origin);f=result.features[0]
                    self.assertEqual(result.seq,source.seq[origin:]+source.seq[:origin]);self.assertEqual(coding(source,source.features[0]),coding(result,f));self.assertEqual([aa for aa,pos in translated_codons(result,f)],expected)
                    self.assertEqual(f.notes,source.features[0].notes)
                    self.assertEqual(result._orientation_summary['verified_coding_features'],int(origin!=0))
                self.assertEqual(source.to_dict(),before)
    def test_reverse_twice_restores_dna_coordinates_and_ordered_oligos_with_audit_history(self):
        for kind in ('simple','origin','spliced','repeat'):
            source=fixture(kind,-1);result=orient_sequence(source,'reverse_complement');restored=orient_sequence(result,'reverse_complement')
            self.assertEqual(restored.seq,source.seq);self.assertEqual(restored.features[0].parts,source.features[0].parts);self.assertEqual(restored.features[0].qualifiers['transl_except'],source.features[0].qualifiers['transl_except'])
            self.assertEqual(len(restored.features[0].qualifiers['gge_coding_remap']),2)
            for original,mapped in zip(source.primers,restored.primers):self.assertEqual(original.to_dict(),mapped.to_dict())
    def test_existing_review_and_unsupported_positional_fields_fail_without_source_changes(self):
        for qualifier,value in [('gge_translation_review','User review required'),('anticodon','(pos:1..3,aa:Sec)'),('rpt_unit_range','1..3'),('tag_peptide','1..3')]:
            source=fixture();source.features[0].qualifiers[qualifier]=value;before=copy.deepcopy(source.to_dict())
            for operation,origin in [('reverse_complement',0),('rotate_origin',20)]:
                with self.assertRaises(ValueError):orient_sequence(source,operation,origin)
                self.assertEqual(source.to_dict(),before)
    def test_invalid_exception_and_implicit_reverse_origin_are_rejected_atomically(self):
        for expression in ('(pos:1..1000000000,aa:Sec)','(pos:<14..16,aa:Sec)','(pos:14,aa:TERM)','(pos:J00194:14..16,aa:Sec)','(pos:1..3,aa:Sec)'):
            source=fixture();source.features[0].qualifiers['transl_except']=expression;before=copy.deepcopy(source.to_dict())
            with self.assertRaisesRegex(ValueError,'transl_except'):orient_sequence(source,'reverse_complement')
            self.assertEqual(source.to_dict(),before)
        source=fixture('origin',-1);f=source.features[0];f.parts=[];f.start=75;f.end=7
        with self.assertRaisesRegex(ValueError,'review'):orient_sequence(source,'reverse_complement')
    def test_noop_with_unsupported_fields_retains_original_metadata_and_history(self):
        source=fixture();source.features[0].qualifiers['anticodon']='original';before=copy.deepcopy(source.to_dict());result=orient_sequence(source,'rotate_origin',0)
        self.assertEqual(result.to_dict(),before);core=CoreEngine();core.set_sequence(source);self.assertFalse(core.orient_sequence('rotate_origin',0));self.assertFalse(core.can_undo)
    def test_flagged_nonpositional_slippage_keeps_its_existing_review(self):
        source=fixture('repeat');q=source.features[0].qualifiers;q.pop('transl_except');q['gge_translation_review']='Original unresolved coding order';result=orient_sequence(source,'reverse_complement')
        self.assertEqual(result.features[0].qualifiers['gge_translation_review'],q['gge_translation_review']);self.assertEqual(result._orientation_summary,dict(verified_coding_features=0,review_coding_features=1))
    def test_unverifiable_nonpositional_slippage_is_retained_with_review(self):
        source=fixture('repeat');q=source.features[0].qualifiers;q.pop('transl_except');q['transl_table']='999';result=orient_sequence(source,'rotate_origin',20)
        self.assertTrue(result.features[0].qualifiers.get('gge_translation_review'));self.assertEqual(coding(result,result.features[0]),coding(source,source.features[0]))
    def test_engine_undo_redo_restores_exact_qualifiers_and_review_state(self):
        source=fixture('origin',-1);core=CoreEngine();core.set_sequence(source);before=copy.deepcopy(source.to_dict());core.orient_sequence('rotate_origin',78);after=copy.deepcopy(core.sequence.to_dict());core.undo();self.assertEqual(core.sequence.to_dict(),before);core.redo();self.assertEqual(core.sequence.to_dict(),after)
        self.assertEqual(core.history[-1].kind,'orientation')
    def test_native_dna_and_genbank_persistence_keep_oriented_exception(self):
        result=orient_sequence(fixture('repeat',-1),'rotate_origin',23);expected=[aa for aa,pos in translated_codons(result,result.features[0])]
        with tempfile.TemporaryDirectory() as folder:
            for suffix in ('.gge','.dna','.gb'):
                path=str(Path(folder)/('oriented'+suffix));writer=CoreEngine();writer.set_sequence(result.clone());writer.save(path);reader=CoreEngine();reader.load_file(path)
                self.assertEqual([aa for aa,pos in translated_codons(reader.sequence,reader.sequence.features[0])],expected);self.assertIn('DNA orientation',str(reader.sequence.features[0].qualifiers['gge_coding_remap']))

class OrientationTranslationUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.app=QApplication.instance() or QApplication([])
    def cleanup(self,p):p.close();p.deleteLater();QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
    def test_preview_reports_verified_features_and_rejects_bad_exceptions_without_edits(self):
        from ui.sequence_orientation_dialog import SequenceOrientationDialog
        source=fixture('origin',-1);before=copy.deepcopy(source.to_dict());d=SequenceOrientationDialog(source,'rotate_origin',78);self.addCleanup(self.cleanup,d)
        self.assertTrue(d.apply_button.isEnabled());self.assertIn('verified in 1 feature',d.summary.text());self.assertEqual(source.to_dict(),before)
        self.assertEqual(d.summary.textFormat(),Qt.PlainText)
        bad=fixture();bad.features[0].qualifiers['transl_except']='(pos:1..1000000000,aa:Sec)';d2=SequenceOrientationDialog(bad,'reverse_complement');self.addCleanup(self.cleanup,d2);self.assertFalse(d2.apply_button.isEnabled());self.assertIn('transl_except',d2.summary.text())
    def test_changed_qualifier_during_preview_cannot_apply_an_unreviewed_orientation(self):
        from ui.main_window import MainWindow
        from ui.sequence_orientation_dialog import SequenceOrientationDialog
        window=MainWindow();self.addCleanup(window.deleteLater);source=fixture();window.core.set_sequence(source);old_dna=source.seq
        def accepted(dialog):
            source.features[0].qualifiers['transl_except']='(pos:1..3,aa:Sec)'
            return QDialog.Accepted
        with patch.object(SequenceOrientationDialog,'exec',accepted),patch('ui.main_window.QMessageBox.warning') as warning,patch.object(window.core,'orient_sequence') as apply:
            window._orient_document('reverse_complement');apply.assert_not_called();warning.assert_called_once()
        self.assertEqual(source.seq,old_dna);self.assertFalse(window.core.can_undo)
