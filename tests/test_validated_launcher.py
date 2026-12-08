"""Launcher validation never substitutes an archived executable or follows arbitrary paths."""
import json,os,shutil,subprocess,tempfile,unittest
from pathlib import Path


@unittest.skipUnless(os.name=='nt','Windows launcher')
class ValidatedLauncherTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='gene launcher ');self.addCleanup(self.temp.cleanup);self.root=Path(self.temp.name)
        shutil.copyfile(Path(__file__).resolve().parents[1]/'launch_validated.ps1',self.root/'launch_validated.ps1')
        self.manifest=self.root/'dist/latest-build.txt';self.manifest.parent.mkdir()
        self.relative='dist/preview-0.9.0-73/GovindeGeneEditor/GovindeGeneEditor.exe';self.app=self.root/self.relative
        self.app.parent.mkdir(parents=True);self.app.write_bytes(b'Generated non-executable fixture');(self.app.parent/'_internal').mkdir()
        self.manifest.write_text(self.relative+'\n',encoding='utf-8')
    def check(self):return subprocess.run(['powershell.exe','-NoProfile','-ExecutionPolicy','Bypass','-File',str(self.root/'launch_validated.ps1'),'-CheckOnly'],capture_output=True,text=True,timeout=15)
    def test_valid_path_in_folder_with_spaces(self):
        result=self.check();self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        data=json.loads(result.stdout);self.assertTrue(data['valid']);self.assertEqual(Path(data['executable']),self.app)
    def test_missing_selected_executable_never_uses_old_build(self):
        self.app.unlink();old=self.root/'dist/preview-0.9.0-8/GovindeGeneEditor/GovindeGeneEditor.exe';old.parent.mkdir(parents=True);old.write_bytes(b'Archived fixture')
        result=self.check();self.assertNotEqual(result.returncode,0);self.assertIn('older application has not been opened',result.stdout)
    def test_incomplete_folder_requires_internal(self):
        (self.app.parent/'_internal').rmdir();result=self.check();self.assertNotEqual(result.returncode,0);self.assertIn('_internal',result.stdout)
    def test_missing_manifest_has_clear_error(self):
        self.manifest.unlink();result=self.check();self.assertNotEqual(result.returncode,0);self.assertIn('entry is missing',result.stdout)
    def test_traversal_absolute_commands_and_multiple_entries_are_rejected(self):
        for value in ('../GovindeGeneEditor.exe','C:/Windows/System32/calc.exe','dist/../GovindeGeneEditor/GovindeGeneEditor.exe','dist/a/GovindeGeneEditor/GovindeGeneEditor.exe";calc','\n'+self.relative+'\n',self.relative+'\n'+self.relative):
            self.manifest.write_text(value,encoding='utf-8');result=self.check();self.assertNotEqual(result.returncode,0,value)


if __name__=='__main__':unittest.main()
