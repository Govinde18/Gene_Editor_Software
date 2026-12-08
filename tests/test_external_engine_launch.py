"""Frozen Windows children get independent DLL search paths, restored on failure."""
import os,sys,tempfile,unittest,ctypes
from pathlib import Path
from unittest.mock import patch
from core.process_runner import _external_launch

class ExternalLaunchTests(unittest.TestCase):
    def test_source_launch_preserves_explicit_environment(self):
        supplied={'PATH':'generated'}
        with patch.object(sys,'frozen',False,create=True):
            with _external_launch(supplied) as actual:self.assertIs(actual,supplied)
    @unittest.skipUnless(os.name=='nt','Windows DLL search behavior')
    def test_frozen_launch_restores_directory_and_preserves_engine_path(self):
        kernel=ctypes.windll.kernel32
        def directory():
            n=kernel.GetDllDirectoryW(0,None);buf=ctypes.create_unicode_buffer(n+1)
            kernel.GetDllDirectoryW(len(buf),buf);return buf.value
        before=directory()
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);engine=root/'third_party'/'mafft'/'bin';hook=root/'PySide6'
            inherited=str(hook)+os.pathsep+os.environ.get('PATH','')
            explicit=dict(os.environ,PATH=str(engine)+os.pathsep+inherited)
            with patch.object(sys,'frozen',True,create=True),patch.object(sys,'_MEIPASS',folder,create=True),patch.dict(os.environ,{'PATH':inherited}):
                with _external_launch(explicit) as child:
                    self.assertEqual(directory(),'')
                    self.assertIn(str(engine),child['PATH'].split(os.pathsep))
                    self.assertNotIn(str(hook),child['PATH'].split(os.pathsep))
                    self.assertNotEqual(child['PATH'],explicit['PATH'])
                self.assertEqual(directory(),before)
                with self.assertRaisesRegex(ValueError,'generated failure'):
                    with _external_launch(explicit):raise ValueError('generated failure')
                self.assertEqual(directory(),before)
