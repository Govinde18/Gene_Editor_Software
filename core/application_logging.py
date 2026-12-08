"""Bounded per-user diagnostics for windowed builds, including read-only installs."""
import atexit,logging,os,tempfile,threading
from pathlib import Path
from logging.handlers import RotatingFileHandler


class _QuietRotatingHandler(RotatingFileHandler):
    def handleError(self,record):pass  # A full/unavailable log disk must not recurse through redirected stderr.


class DiagnosticStream:
    encoding='utf-8'
    errors='backslashreplace'
    def __init__(self,path,max_bytes=2_000_000):
        self.path=Path(path);self.path.parent.mkdir(parents=True,exist_ok=True)
        self.handler=_QuietRotatingHandler(self.path,maxBytes=max_bytes,backupCount=2,encoding='utf-8',errors='backslashreplace')
        self.handler.setFormatter(logging.Formatter('%(asctime)s %(message)s'));self.pending='';self.closed=False;self.lock=threading.RLock()
    def _line(self,text):
        if len(text)>65536:text=text[:65536]+' [diagnostic line truncated]'
        if text:self.handler.handle(logging.LogRecord('GovindeGeneEditor',logging.INFO,'',0,text,(),None))
    def write(self,text):
        if not isinstance(text,str):raise TypeError('Diagnostic text must be a string')
        with self.lock:
            if self.closed:raise ValueError('Diagnostic stream is closed')
            self.pending+=text
            while '\n' in self.pending:
                line,self.pending=self.pending.split('\n',1);self._line(line.rstrip('\r'))
            if len(self.pending)>65536:self._line(self.pending);self.pending=''
        return len(text)
    def flush(self):
        with self.lock:
            if not self.closed:
                self._line(self.pending);self.pending=''
                try:self.handler.flush()
                except OSError:pass
    def close(self):
        with self.lock:
            if not self.closed:
                self.flush()
                try:self.handler.close()
                except OSError:pass
                self.closed=True
    def isatty(self):return False
    def writable(self):return not self.closed
    def fileno(self):return self.handler.stream.fileno()


def create_diagnostic_stream(directory=None,max_bytes=2_000_000):
    if directory is not None:return DiagnosticStream(Path(directory)/'application.log',max_bytes)
    candidates=[]
    if os.environ.get('LOCALAPPDATA'):candidates.append(Path(os.environ['LOCALAPPDATA'])/'GovindeGeneEditor'/'logs')
    candidates.append(Path(tempfile.gettempdir())/'GovindeGeneEditor'/'logs')
    last=None
    for folder in candidates:
        try:
            stream=DiagnosticStream(folder/'application.log',max_bytes);atexit.register(stream.close);return stream
        except OSError as error:last=error
    raise last
