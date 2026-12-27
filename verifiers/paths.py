"""Small helper imported by verify_y_fast.py, verify_y2.py, verify_r.py and verify_r2.py.  It contains no mathematics.

It replaces the project file of the same name, which took its memory reading from a module of the generator.  The verifiers are unchanged.
guard(limit) stops the process with exit code 3 if its peak memory exceeds the limit in GiB; ACC_MEMORY_LIMIT_GIB overrides the limit."""
import os, sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
sys.dont_write_bytecode = True

def peak():
    """peak resident memory of this process in GiB"""
    if os.name == 'nt':
        import ctypes, ctypes.wintypes as w
        class M(ctypes.Structure):
            _fields_ = [('cb', w.DWORD), ('pf', w.DWORD)] + [(x, ctypes.c_size_t) for x in ('peak', 'ws', 'a', 'b', 'c', 'd', 'e', 'f')]
        m = M(); m.cb = ctypes.sizeof(M); k = ctypes.windll.kernel32
        k.GetCurrentProcess.restype = w.HANDLE
        k.K32GetProcessMemoryInfo.argtypes = [w.HANDLE, ctypes.c_void_p, w.DWORD]
        k.K32GetProcessMemoryInfo(k.GetCurrentProcess(), ctypes.byref(m), m.cb)
        return m.peak / 2**30
    import resource
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 2**30 if sys.platform == 'darwin' else r / 2**20

def guard(limit=5.6):
    import threading, time
    limit = float(os.environ.get('ACC_MEMORY_LIMIT_GIB', limit))
    def go():
        while True:
            if peak() > limit:
                print('MEMORY GUARD: stop at', peak(), flush=True); os._exit(3)
            time.sleep(.5)
    threading.Thread(target=go, daemon=True).start()
