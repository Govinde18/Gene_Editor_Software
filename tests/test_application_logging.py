"""Windowed diagnostics stay per-user, preserve Unicode and bound retained files."""
import tempfile,unittest
from pathlib import Path
from unittest.mock import patch
from core.application_logging import create_diagnostic_stream


class ApplicationLoggingTests(unittest.TestCase):
    def test_lines_and_final_partial_text_are_preserved_as_utf8(self):
        with tempfile.TemporaryDirectory() as folder:
            stream=create_diagnostic_stream(folder);stream.write('α report');stream.write(' complete\nnext');stream.close()
            text=(Path(folder)/'application.log').read_text(encoding='utf-8');self.assertIn('α report complete',text);self.assertIn('next',text);self.assertTrue(stream.closed)
    def test_rotation_keeps_at_most_current_and_two_backups(self):
        with tempfile.TemporaryDirectory() as folder:
            stream=create_diagnostic_stream(folder,max_bytes=200)
            for index in range(100):stream.write(f'Generated diagnostic {index}: '+('x'*80)+'\n')
            stream.close();files=list(Path(folder).glob('application.log*'));self.assertEqual(len(files),3);self.assertTrue(all(path.stat().st_size<350 for path in files))
    def test_default_uses_local_app_data_instead_of_executable_folder(self):
        with tempfile.TemporaryDirectory() as folder,patch.dict('os.environ',{'LOCALAPPDATA':folder}):
            stream=create_diagnostic_stream();stream.write('Generated path check\n');stream.close()
            self.assertEqual(stream.path,Path(folder)/'GovindeGeneEditor/logs/application.log');self.assertTrue(stream.path.exists())
    def test_unavailable_log_disk_does_not_recurse_or_mask_application_errors(self):
        with tempfile.TemporaryDirectory() as folder:
            stream=create_diagnostic_stream(folder)
            with patch.object(stream.handler.stream,'write',side_effect=OSError('Generated full disk')):self.assertEqual(stream.write('Application diagnostic\n'),23)
            stream.close()


if __name__=='__main__':unittest.main()
