"""List what a pickle file would import, WITHOUT loading it.

Loading a pickle can execute code.  This script only reads the opcode stream (pickletools.genops); nothing is executed.
It accepts a file if every imported name is on the short allow-list below, and prints the text strings if --strings is given.
usage: python scan_pickle.py [--strings] file.pkl [file.pkl ...]"""
import pickletools, sys

ALLOWED = {
    ('__main__', 'Model'), ('fractions', 'Fraction'),
    ('numpy', 'ndarray'), ('numpy', 'dtype'),
    ('numpy._core.multiarray', '_reconstruct'), ('numpy._core.multiarray', 'scalar'),
    ('numpy.core.multiarray', '_reconstruct'), ('numpy.core.multiarray', 'scalar'),
    ('numpy._core.numeric', '_frombuffer'), ('_codecs', 'encode'),
}
TEXT = {'SHORT_BINUNICODE', 'BINUNICODE', 'BINUNICODE8', 'UNICODE'}
IGNORE = {'MEMOIZE', 'PUT', 'BINPUT', 'LONG_BINPUT', 'FRAME', 'PROTO'}

def scan(path):
    names, strings, recent, memo, last = set(), set(), [], {}, None
    with open(path, 'rb') as f:
        for op, arg, _ in pickletools.genops(f):
            if op.name in TEXT:
                strings.add(arg); recent = (recent + [arg])[-2:]; last = arg
            elif op.name == 'MEMOIZE':
                memo[len(memo)] = last
            elif op.name in ('BINPUT', 'LONG_BINPUT', 'PUT'):
                memo[int(arg)] = last
            elif op.name in ('BINGET', 'LONG_BINGET', 'GET'):
                v = memo.get(int(arg)); last = v
                if isinstance(v, str): recent = (recent + [v])[-2:]
            elif op.name == 'STACK_GLOBAL':
                names.add(tuple(recent)); last = None
            elif op.name == 'GLOBAL':
                names.add(tuple(arg.split(' ', 1))); last = None
            elif op.name in ('INST', 'EXT1', 'EXT2', 'EXT4', 'PERSID', 'BINPERSID'):
                names.add((op.name, str(arg)))
            elif op.name not in IGNORE:
                last = None
    return names, strings

if __name__ == '__main__':
    a = sys.argv[1:]; show = '--strings' in a; bad = 0
    for p in [x for x in a if x != '--strings']:
        names, strings = scan(p); extra = names - ALLOWED; bad += bool(extra)
        print('OK     ' if not extra else 'REFUSED', p.replace('\\', '/').split('/')[-1], 'imports:', ', '.join(sorted('.'.join(n) for n in names)) or 'none')
        if extra: print('        not on the allow-list:', sorted(extra))
        if show: print('        strings:', sorted(strings)[:60])
    sys.exit(1 if bad else 0)
