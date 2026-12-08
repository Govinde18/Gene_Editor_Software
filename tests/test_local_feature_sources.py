"""Reference interoperability uses generated files, never redistributed catalogues."""
import os,struct,tempfile,json,unittest,copy
from pathlib import Path
from unittest.mock import patch
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
os.environ.setdefault('GOVINDE_LOCAL_FEATURES','0')
from core.feature_sources import read_feature_reference,available_library,installed_library_path
from core.feature_library import FeatureLibrary
from core.sequence import Sequence

def reference(path):
    from xml.etree.ElementTree import Element,SubElement,tostring
    entries=[('Kozak sequence','misc_feature','GCCACCATGG'),('Generated promoter','promoter','TTGACATCTAGACTGATCAGTGCTAGTACGATCGATGACCTAG'),('Ambiguous reference','misc_feature','ACGTRYSWKMBDHVNACGT')]
    dna='';root=Element('Features')
    for name,kind,text in entries:
        f=SubElement(root,'Feature',name=name,type=kind,directionality='1');SubElement(f,'Segment',range=f'{len(dna)+1}-{len(dna)+len(text)}',color='#123456');dna+=text
    def packet(k,b):return bytes([k])+struct.pack('>I',len(b))+b
    path.write_bytes(packet(9,b'SnapGene'+struct.pack('>HHH',1,15,20))+packet(0,b'\x02'+dna.encode())+packet(10,tostring(root)))
    return entries

class LocalReferenceTests(unittest.TestCase):
    def test_all_supported_features_import_and_flags_roundtrip_without_writing_source(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'reference.ftrs';entries=reference(p);before=p.read_bytes();lib,report=read_feature_reference(p)
            self.assertEqual(report['source_features'],3);self.assertEqual(report['loaded_templates'],3);self.assertEqual(report['skipped'],[])
            self.assertTrue(lib.templates[0]['allow_short']);self.assertTrue(lib.templates[2]['allow_ambiguity'])
            saved=Path(folder)/'custom.ggefeatures';lib.save(saved);self.assertEqual(FeatureLibrary.load(saved).templates,lib.templates)
            self.assertEqual(p.read_bytes(),before)

    def test_short_kozak_is_found_on_both_strands_and_circular_origin(self):
        from core.primers import reverse_complement
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'reference.ftrs';reference(p);lib,r=read_feature_reference(p)
            for strand in (1,-1):
                dna='AAA'+'GCCACCATGG'+'TTTT'
                if strand<0:dna=reverse_complement(dna)
                s=Sequence(seq=dna[7:]+dna[:7],topology='circular')
                f=next(f for f in lib.detect(s) if f.name=='Kozak sequence' and f.strand==strand)
                self.assertEqual(f.qualifiers['gge_match_short_motif'],'true');self.assertTrue(f.parts)

    def test_iupac_reference_matches_concrete_bases_without_claiming_literal_identity(self):
        lib=FeatureLibrary([dict(name='Consensus',sequence='GCCRCCATGG',allow_short=True,allow_ambiguity=True)])
        for base in 'AG':
            hits=lib.detect(Sequence(seq='TTT'+'GCC'+base+'CCATGG'+'TTT',topology='linear'))
            self.assertEqual(len(hits),1);f=hits[0];self.assertEqual(f.qualifiers['gge_match_method'],'iupac_dna');self.assertEqual(f.qualifiers['gge_match_compatible'],'1.000000')
            self.assertEqual(f.qualifiers['gge_match_identity'],'0.900000')
        for base in 'CTN':self.assertEqual(lib.detect(Sequence(seq='GCC'+base+'CCATGG',topology='linear')),[])
        with self.assertRaises(ValueError):FeatureLibrary([dict(name='Not explicit',sequence='N'*20)])

    def test_ambiguous_cds_never_inherits_a_reference_protein_claim(self):
        lib=FeatureLibrary([dict(name='Uncertain CDS',type='CDS',sequence='ATGNNNGCCTAA',allow_short=True,allow_ambiguity=True,qualifiers={'translation':['OLD'],'codon_start':['1']})])
        f=lib.detect(Sequence(seq='ATGAAAGCCTAA',topology='linear'))[0]
        self.assertEqual(f.type,'misc_feature');self.assertNotIn('translation',f.qualifiers)

    def test_merge_is_in_memory_and_disabled_or_missing_install_is_a_normal_fallback(self):
        from core.common_features import default_library
        self.assertEqual(len(default_library().templates),102)
        with patch.dict(os.environ,{'GOVINDE_LOCAL_FEATURES':'0'}):self.assertIsNone(installed_library_path())
        with patch('core.feature_sources.installed_library_path',return_value=None):
            lib,report=available_library();self.assertIsNone(report);self.assertEqual(len(lib.templates),102)
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'reference.ftrs';reference(p);before=set(Path(folder).iterdir());lib,r=available_library(p)
            self.assertEqual(r['source_features'],3);self.assertGreater(len(lib.templates),102);self.assertEqual(set(Path(folder).iterdir()),before)

    def test_truncated_or_unannotated_reference_fails_explicitly(self):
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'bad.ftrs';p.write_bytes(b'not a feature reference')
            with self.assertRaises(ValueError):read_feature_reference(p)
            reference(p);p.write_bytes(p.read_bytes()[:-7])
            with self.assertRaises(ValueError):read_feature_reference(p)

    def test_independent_cmv_matches_public_vector_and_kozak_matches_purine_variants(self):
        from checks.curate_cmv_promoter import template
        from core.common_features import default_library
        from Bio import SeqIO
        t=template();lib=default_library();self.assertIn(t,lib.templates)
        r=SeqIO.read(Path(__file__).resolve().parents[1]/'third_party/common_features/U55762.1.gb','genbank')
        names={f.name for f in lib.detect(Sequence(seq=str(r.seq),topology='circular'))}
        self.assertIn(t['name'],names);self.assertIn('Kozak consensus sequence',names)

    def test_installed_definition_is_preferred_to_an_overlapping_independent_region(self):
        from core.features import Feature
        from core.feature_proposals import recommend_proposals
        q={'gge_match_method':'exact_dna','gge_match_identity':'1','gge_match_coverage':'1'}
        broad=Feature(name='Independent full promoter',type='promoter',start=0,end=589,qualifiers=q)
        local=Feature(name='CMV promoter',type='promoter',start=364,end=568,qualifiers={**q,'gge_library_file':'generated-reference.ftrs'})
        unchecked,notes=recommend_proposals([broad,local],{});self.assertEqual(unchecked,{0})

    def test_repeated_mcs_definitions_are_alternatives_without_merging_unrelated_misc_features(self):
        from core.features import Feature
        from core.feature_proposals import recommend_proposals
        q={'gge_match_method':'exact_dna','gge_match_identity':'1','gge_match_coverage':'1'}
        features=[Feature(name='MCS',type='misc_feature',start=10,end=90,qualifiers=q),Feature(name='MCS',type='misc_feature',start=20,end=80,qualifiers=q),Feature(name='Different element',type='misc_feature',start=20,end=80,qualifiers=q)]
        unchecked,notes=recommend_proposals(features,{});self.assertEqual(unchecked,{1})

class LocalReferenceUITests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from PySide6.QtWidgets import QApplication
        cls.app=QApplication.instance() or QApplication([])

    def test_installed_library_is_never_probed_and_reference_requires_explicit_open(self):
        from core.engine import CoreEngine
        from ui.feature_library_dialog import FeatureLibraryDialog
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'reference.ftrs';reference(p);core=CoreEngine();core.set_sequence(Sequence(seq='GCCACCATGG',topology='linear'));before=copy.deepcopy(core.sequence.to_dict())
            with patch('core.feature_sources.installed_library_path',return_value=p) as probe:d=FeatureLibraryDialog(core)
            try:
                probe.assert_not_called();self.assertEqual(len(d.library.templates),102);self.assertIsNone(d.local_report)
                with patch('ui.feature_library_dialog.QFileDialog.getOpenFileName',return_value=(str(p),'')):d.load()
                self.assertEqual(d.local_report['source_features'],3);self.assertIn('User-selected',d.library_source_label.text())
                self.assertEqual(core.sequence.to_dict(),before)
            finally:d.reject();d.deleteLater()

    def test_short_and_iupac_matches_start_unchecked_and_require_explicit_choice(self):
        from core.engine import CoreEngine
        from ui.feature_library_dialog import FeatureLibraryDialog
        from PySide6.QtCore import Qt
        lib=FeatureLibrary([dict(name='Kozak',sequence='GCCRCCATGG',allow_short=True,allow_ambiguity=True)])
        c=CoreEngine();c.set_sequence(Sequence(seq='GCCACCATGG',topology='linear'));d=FeatureLibraryDialog(c,lib)
        try:
            with patch.object(d.job,'start'):d.detect()
            d.completed({'features':[f.to_dict() for f in lib.detect(c.sequence)]})
            self.assertEqual(d.matches.item(0,0).checkState(),Qt.Unchecked);d.set_visible_checks(True);self.assertFalse(d.apply_button.isEnabled())
            d.matches.item(0,0).setCheckState(Qt.Checked);d.apply();self.assertEqual(len(c.sequence.features),1);c.undo();self.assertEqual(c.sequence.features,[])
        finally:d.reject();d.deleteLater()

    def test_corrupt_installed_library_cannot_affect_default_detection(self):
        from core.engine import CoreEngine
        from ui.feature_library_dialog import FeatureLibraryDialog
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'bad.ftrs';p.write_bytes(b'bad');core=CoreEngine()
            with patch('core.feature_sources.installed_library_path',return_value=p) as probe:d=FeatureLibraryDialog(core)
            try:self.assertEqual(len(d.library.templates),102);self.assertEqual(d.library_source_label.text(),'Independent built-in library');probe.assert_not_called()
            finally:d.reject();d.deleteLater()

if __name__=='__main__':unittest.main()
