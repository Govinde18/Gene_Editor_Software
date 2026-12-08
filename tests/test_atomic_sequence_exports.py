"""An interrupted export must preserve an existing destination and editing state."""
import unittest,tempfile
from pathlib import Path
from unittest.mock import patch
from core.engine import CoreEngine
from core.sequence import Sequence


class AtomicSequenceExportTests(unittest.TestCase):
    def test_failed_writers_preserve_destination_and_dirty_document(self):
        core=CoreEngine();core.set_sequence(Sequence(name='Generated export',seq='ACGT'*20));core._set_dirty(True);core.file_path='source.gge';saved=[];core.subscribe('sequence_saved',saved.append)
        cases=[('gb','core.file_io.genbank_writer.write_genbank',core.save_genbank),('dna','core.file_io.snapgene_writer.write_snapgene',core.save_dna)]
        with tempfile.TemporaryDirectory() as folder:
            for suffix,target,export in cases:
                path=Path(folder)/('existing.'+suffix);path.write_bytes(b'preserve existing file')
                def interrupted(source,temporary):Path(temporary).write_bytes(b'partial bytes');raise OSError('Generated interruption')
                with patch(target,side_effect=interrupted):
                    with self.assertRaises(OSError):export(str(path))
                self.assertEqual(path.read_bytes(),b'preserve existing file');self.assertFalse(list(Path(folder).glob('.gge-export-*')))
                self.assertTrue(core.dirty);self.assertEqual(core.file_path,'source.gge');self.assertFalse(saved)

    def test_successful_exports_keep_source_path_and_use_utf8_single_line_fasta_header(self):
        core=CoreEngine();core.set_sequence(Sequence(name='α reporter\nsecond line',seq='ACGT'*20,topology='linear'));core._set_dirty(True);core.file_path='source.gge'
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'sequence.fa';core.save_fasta(str(path));text=path.read_text(encoding='utf-8')
            self.assertEqual(text.splitlines()[0],'>α reporter second line');self.assertEqual(''.join(text.splitlines()[1:]),core.seq_str)
            self.assertEqual(core.file_path,'source.gge');self.assertTrue(core.dirty)

    def test_failed_atomic_replace_preserves_old_file_and_cleans_temporary(self):
        core=CoreEngine();core.set_sequence(Sequence(seq='ACGT'))
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'sequence.fa';path.write_bytes(b'keep')
            with patch('core.engine.os.replace',side_effect=OSError('Destination busy')):
                with self.assertRaises(OSError):core.save_fasta(str(path))
            self.assertEqual(path.read_bytes(),b'keep');self.assertFalse(list(Path(folder).glob('.gge-export-*')))


if __name__=='__main__':unittest.main()
