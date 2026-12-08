"""Run the source suite with explicit deferred Qt cleanup between tests."""
import os,sys,gc,json,argparse,unittest,time
from pathlib import Path
os.environ.setdefault('QT_QPA_PLATFORM','offscreen')
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root));sys.path.insert(1,str(root/'tests'))

class QtResult(unittest.TextTestResult):
    def stopTest(self,test):
        super().stopTest(test)
        from PySide6.QtCore import QCoreApplication,QEvent
        if QCoreApplication.instance() is not None:
            QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)
        gc.collect()
        if QCoreApplication.instance() is not None:QCoreApplication.sendPostedEvents(None,QEvent.DeferredDelete)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--report',required=True);parser.add_argument('--preload-rna',action='store_true');parser.add_argument('--native-window',action='store_true');parser.add_argument('modules',nargs='*');args=parser.parse_args()
    if args.preload_rna:
        # Source wheels can ship conflicting C++ runtimes. Load ViennaRNA first,
        # matching its standalone tests. Frozen apps bundle consistent runtimes.
        import RNA
    anchor=None
    if args.native_window:
        from PySide6.QtWidgets import QApplication,QWidget
        app=QApplication.instance() or QApplication([])
        if app.platformName()!='windows':raise RuntimeError('Native-window checks require QT_QPA_PLATFORM=windows')
        # Windows clipboard ownership requires a shown native window. Keep a
        # generated window alive, as in the real application, across test cases.
        anchor=QWidget();anchor.setWindowTitle('Generated UI validation');anchor.resize(400,100);anchor.show();app.processEvents()
    suite=unittest.defaultTestLoader.loadTestsFromNames(args.modules) if args.modules else unittest.defaultTestLoader.discover(str(root/'tests'),top_level_dir=str(root))
    started=time.monotonic();result=unittest.TextTestRunner(verbosity=2,resultclass=QtResult).run(suite)
    report=dict(passed=result.wasSuccessful(),tests=result.testsRun,failures=len(result.failures),errors=len(result.errors),skipped=len(result.skipped),seconds=round(time.monotonic()-started,3),rna_preloaded=args.preload_rna,native_window=args.native_window,qt_cleanup='DeferredDelete and garbage collection after each test; assertions and tested application behavior are unchanged')
    if anchor is not None:anchor.close();anchor.deleteLater();app.processEvents()
    Path(args.report).write_text(json.dumps(report,indent=2),encoding='utf-8');sys.exit(0 if result.wasSuccessful() else 1)
