"""Bounded subprocesses; Windows job handles stop engine descendants on cancel."""
import os,subprocess,time,sys,threading
from contextlib import contextmanager

_launch_lock=threading.RLock()


@contextmanager
def _external_launch(env):
    """Keep PyInstaller DLLs out of independent engines; restore our search path.

    PyInstaller documents that SetDllDirectory is inherited by child processes.
    MAFFT's Cygwin runtime in particular must resolve its own system libraries.
    The change is process-wide, so serialize the short launch operation only.
    """
    if os.name!='nt' or not getattr(sys,'frozen',False):
        yield env
        return
    import ctypes
    from ctypes import wintypes as w
    kernel=ctypes.WinDLL('kernel32',use_last_error=True)
    kernel.GetDllDirectoryW.argtypes=[w.DWORD,w.LPWSTR];kernel.GetDllDirectoryW.restype=w.DWORD
    kernel.SetDllDirectoryW.argtypes=[w.LPCWSTR];kernel.SetDllDirectoryW.restype=w.BOOL
    child=dict(os.environ if env is None else env)
    root=os.path.normcase(os.path.abspath(sys._MEIPASS))
    def bundled(path):
        try:return os.path.commonpath((root,os.path.normcase(os.path.abspath(path))))==root
        except ValueError:return False
    # Explicit engine PATH entries remain first, including MAFFT's own bin.
    inherited={os.path.normcase(os.path.abspath(p)) for p in os.environ.get('PATH','').split(os.pathsep) if p}
    child['PATH']=os.pathsep.join(p for p in child.get('PATH','').split(os.pathsep)
        if p and not (bundled(p) and os.path.normcase(os.path.abspath(p)) in inherited))
    with _launch_lock:
        size=kernel.GetDllDirectoryW(0,None)
        old=ctypes.create_unicode_buffer(size+1)
        if size:kernel.GetDllDirectoryW(len(old),old)
        if not kernel.SetDllDirectoryW(None):raise ctypes.WinError(ctypes.get_last_error())
        try:yield child
        finally:
            if not kernel.SetDllDirectoryW(old.value if size else None):raise ctypes.WinError(ctypes.get_last_error())


def _job(process):
    if os.name!='nt':return None
    import ctypes
    from ctypes import wintypes as w
    class BASIC(ctypes.Structure):
        _fields_=[('process_time',ctypes.c_longlong),('job_time',ctypes.c_longlong),('flags',w.DWORD),('min_ws',ctypes.c_size_t),('max_ws',ctypes.c_size_t),('active',w.DWORD),('affinity',ctypes.c_size_t),('priority',w.DWORD),('scheduling',w.DWORD)]
    class IO(ctypes.Structure):_fields_=[(n,ctypes.c_ulonglong) for n in ('reads','writes','other','read_bytes','write_bytes','other_bytes')]
    class EXT(ctypes.Structure):_fields_=[('basic',BASIC),('io',IO),('process_memory',ctypes.c_size_t),('job_memory',ctypes.c_size_t),('peak_process',ctypes.c_size_t),('peak_job',ctypes.c_size_t)]
    k=ctypes.WinDLL('kernel32',use_last_error=True);k.CreateJobObjectW.restype=w.HANDLE;k.CreateJobObjectW.argtypes=[ctypes.c_void_p,w.LPCWSTR]
    k.SetInformationJobObject.argtypes=[w.HANDLE,ctypes.c_int,ctypes.c_void_p,w.DWORD];k.AssignProcessToJobObject.argtypes=[w.HANDLE,w.HANDLE];k.CloseHandle.argtypes=[w.HANDLE]
    handle=k.CreateJobObjectW(None,None);info=EXT();info.basic.flags=0x2000
    if not handle or not k.SetInformationJobObject(handle,9,ctypes.byref(info),ctypes.sizeof(info)) or not k.AssignProcessToJobObject(handle,w.HANDLE(int(process._handle))):
        if handle:k.CloseHandle(handle)
        process.kill();process.wait();raise RuntimeError('Cannot start a cancellable external analysis on this Windows session')
    return k,handle


def run_local(args,cwd,stdout,stderr,timeout=150,max_output=20_000_000,env=None):
    flags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0
    with open(stdout,'wb') as out,open(stderr,'wb') as err:
        with _external_launch(env) as child_env:
            process=subprocess.Popen(args,cwd=cwd,stdin=subprocess.DEVNULL,stdout=out,stderr=err,creationflags=flags,env=child_env)
        job=None
        try:
            job=_job(process);started=time.monotonic()
            while process.poll() is None:
                if time.monotonic()-started>timeout:raise ValueError('Analysis exceeded its time limit; use fewer or shorter sequences')
                if any(os.path.getsize(p)>max_output for p in (stdout,stderr)):raise ValueError('Analysis output exceeded its size limit')
                time.sleep(.05)
            if process.returncode:
                with open(stderr,'r',encoding='utf-8',errors='replace') as stream:message=stream.read(5000)
                raise ValueError('Local engine failed: '+message[-2000:])
        finally:
            if process.poll() is None:process.kill();process.wait()
            if job:job[0].CloseHandle(job[1])
