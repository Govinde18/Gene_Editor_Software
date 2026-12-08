"""Public packaging boundaries, explicit reference import, and file compatibility."""
import tempfile,unittest,json,copy
from pathlib import Path
from unittest.mock import patch
from core.sequence import Sequence
from core.features import Feature
from core.feature_sources import available_library,installed_library_path


class PublicReleaseTests(unittest.TestCase):
    def test_defaults_do_not_probe_other_installations(self):
        with patch('core.feature_sources.installed_library_path',side_effect=AssertionError('Probe called')):
            library,report=available_library()
        self.assertEqual(len(library.templates),102);self.assertIsNone(report)
        with patch('pathlib.Path.is_file',side_effect=AssertionError('Filesystem scanned')):self.assertIsNone(installed_library_path())

    def test_public_marker_disables_new_folding_even_when_installed(self):
        import core.distribution_profile as profile
        with tempfile.TemporaryDirectory() as folder:
            Path(folder,'release-profile.json').write_text(json.dumps(dict(profile='public-gpl')))
            with patch.object(profile.sys,'frozen',True,create=True),patch.object(profile.sys,'_MEIPASS',folder,create=True):
                self.assertTrue(profile.public_build());self.assertFalse(profile.rna_folding_available())
                from core.rna import fold_rna
                with self.assertRaisesRegex(ValueError,'unavailable in this distribution'):fold_rna('GGGAAACCC')

    def test_saved_rna_structure_is_readable_without_folding_engine(self):
        from core.rna import RNARecord,save_rna,load_rna,rna_hash
        record=RNARecord(sequence='GGGAAACCC',analysis=dict(reference_sha256=rna_hash('GGGAAACCC'),structure='(((...)))',mfe_kcal_mol=0,temperature_c=37,salt_m=1,engine='Generated saved fixture',model='Read/write test'))
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder,'saved.ggrna');save_rna(record,path)
            with patch('core.distribution_profile.rna_folding_available',return_value=False):self.assertEqual(load_rna(path),record)

    def test_dna_codec_keeps_required_signature_and_unchanged_original_bytes(self):
        from core.file_io.snapgene_parser import decode_snapgene
        from core.file_io.snapgene_writer import encode_snapgene
        sequence=Sequence(name='Generated compatibility',seq='ACGT'*30,features=[Feature(name='Generated',start=8,end=24)])
        raw=encode_snapgene(sequence);self.assertEqual(raw[5:13],b'SnapGene')
        parsed=decode_snapgene(raw);self.assertEqual(encode_snapgene(parsed),raw)
        parsed.seq=parsed.seq+'A';changed=decode_snapgene(encode_snapgene(parsed));self.assertEqual(changed.seq,sequence.seq+'A')
        self.assertEqual(changed.features[0].name,'Generated')

    def test_project_license_is_gpl_and_public_requirements_omit_vienna(self):
        root=Path(__file__).resolve().parents[1]
        self.assertIn('Version 3',(root/'LICENSE').read_text(encoding='utf-8'))
        self.assertIn('any later version',(root/'COPYRIGHT_NOTICE.txt').read_text(encoding='utf-8'))
        self.assertNotIn('ViennaRNA',(root/'requirements.txt').read_text(encoding='utf-8'))
