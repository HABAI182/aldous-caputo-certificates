"""One-click verification of the certificates.  Python standard library only; the verifiers need scripts/requirements.lock.

For every selected job this script
  1. finds the certificate, or downloads it from the GitHub release (the (5,2) file comes in three parts and is reassembled),
  2. compares the SHA-256 values of the certificate and of all verifier files with SHA256SUMS, and stops on a mismatch,
  3. reads the opcodes of a pickle without executing them (scan_pickle.py) before any program loads it,
  4. runs the verifier and accepts the job only if the expected verdict line is printed and the exit code is the expected one.
Logs and summary.json go to run_logs/.

usage: python scripts/reproduce.py [--group compact|quick|standard|all|controls|second|parts] [--only id,id,...] [--list] [--procs N] [--timeout SECONDS] [--no-download]
  quick     the certificates stored in this repository that finish in about a minute each (default)
  standard  every check except the two longest certificates, (5,2) and (4,2,1,1)
  all       everything
  parts     (5,2) and (4,2,1,1) again in ten parts, which can run on different computers
The exit code is 0 only if every selected job passed."""
import argparse, hashlib, json, os, platform, re, subprocess, sys, tempfile, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
VER, CERT, LARGE, LOGS = ROOT / 'verifiers', ROOT / 'certificates', ROOT / 'certificates' / 'large', Path(os.environ.get('ACC_LOG_DIR', ROOT / 'run_logs'))
RELEASE = os.environ.get('ACC_RELEASE_URL', 'https://github.com/HABAI182/aldous-caputo-certificates/releases/download/v1.0.0')
PARTS = {'exact3b_5_2.pkl': ['exact3b_5_2.pkl.part0', 'exact3b_5_2.pkl.part1', 'exact3b_5_2.pkl.part2']}
COMPACT = ['n7_52_compact', 'n7_52_compact_second', 'ctl_52_compact', 'n8_44_compact', 'n8_44_compact_second', 'ctl_44_compact']
QUICK = COMPACT + ['n7_322', 'n7_331', 'n7_43', 'n7_322_second', 'n7_331_second', 'n7_43_second', 'mu3_221', 'mu3_221_second', 'mu3_321_second', 'n8_422_second', 'n8_62_second', 'ctl_221', 'ctl_221_second', 'ctl_321_second', 'ctl_331_G', 'ctl_331_B', 'ctl_331_C', 'ctl_422_second']
LONG = ('n7_52', 'n7_52_second', 'n8_4211', 'n8_4211_second')

def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''): h.update(b)
    return h.hexdigest()

def sums():
    out = {}
    for source, prefix in (('SHA256SUMS', ''), ('SHA256SUMS.release', 'release:')):
        for line in (ROOT / source).read_text().splitlines():
            if line.strip(): h, name = line.split(maxsplit=1); out[prefix + name.lstrip('*')] = h
    return out

def download(name, target):
    print(f'  downloading {name}', flush=True); tmp = target.with_name(target.name + '.part')
    for attempt in range(4):
        try:
            with urllib.request.urlopen(f'{RELEASE}/{name}', timeout=60) as r, open(tmp, 'wb') as f:
                while b := r.read(1 << 20): f.write(b)
            break
        except OSError as e:
            print(f'  attempt {attempt + 1} failed: {e}', flush=True)
            if attempt == 3: raise
            time.sleep(5 * (attempt + 1))
    os.replace(tmp, target)

def certificate(name, expected, allow_download, done={}):
    if name in done: return done[name]
    p = CERT / name if (CERT / name).exists() else LARGE / name
    if not p.exists():
        if not allow_download: raise SystemExit(f'{name} is missing and --no-download was given')
        LARGE.mkdir(parents=True, exist_ok=True)
        if name in PARTS:
            for q in PARTS[name]:
                if not (LARGE / q).exists(): download(q, LARGE / q)
                if sha256(LARGE / q) != expected['release:' + q]: raise SystemExit(f'SHA-256 mismatch for {q}')
            with open(str(p) + '.part', 'wb') as out:
                for q in PARTS[name]:
                    with open(LARGE / q, 'rb') as f:
                        while b := f.read(1 << 22): out.write(b)
            os.replace(str(p) + '.part', p)
            for q in PARTS[name]: (LARGE / q).unlink()
        else: download(name, p)
    h = sha256(p); want = expected.get('certificates/' + name) or expected.get('release:' + name)
    if h != want: raise SystemExit(f'REFUSED: {name} has SHA-256 {h}, expected {want}')
    if name.endswith('.pkl'):
        r = subprocess.run([sys.executable, str(ROOT / 'scripts' / 'scan_pickle.py'), str(p)], capture_output=True, text=True)
        if r.returncode: raise SystemExit('REFUSED: ' + r.stdout)
    print(f'  {name}: SHA-256 {h[:16]}... as recorded', flush=True); done[name] = p
    return p

def peak():
    """largest peak memory in GiB of any single child process so far (Linux and macOS only)"""
    try: import resource
    except ImportError: return None
    return round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / (2**30 if sys.platform == 'darwin' else 2**20), 2)

def run(job, path, tmp, a):
    sub = {'{cert}': str(path), '{tmp}': str(tmp), '{verifiers}': str(VER), '{procs}': str(a.procs)}; cmd = []
    for c in job['cmd']:
        for k, v in sub.items(): c = c.replace(k, v)
        cmd.append(str(VER / c) if re.fullmatch(r'\w+\.py', c) else c)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1'); t = time.time(); log = LOGS / (job['id'] + '.txt')
    with open(log, 'w', encoding='utf-8') as f:
        try: code = subprocess.run([sys.executable, '-B', *cmd], stdout=f, stderr=subprocess.STDOUT, env=env, cwd=VER, timeout=a.timeout).returncode
        except subprocess.TimeoutExpired: code = 'timeout'
    text = log.read_text(encoding='utf-8', errors='replace'); want = job.get('expect_exit', 0)
    good = code != 'timeout' and job['expect'] in text and (want is None or code == want)
    if job['kind'] == 'control': good = good and 'DETERMINISTICALLY VERIFIED' not in text
    last = [l for l in text.splitlines() if l.strip()][-1:] or ['(no output)']
    return dict(id=job['id'], certificate=job['cert'], kind=job['kind'], verifier=[c for c in job['cmd'] if c.endswith('.py')][0], result='timeout' if code == 'timeout' else 'as expected' if good else 'FAILED', exit_code=code, seconds=round(time.time() - t, 1), peak_gib_so_far=peak(), last_line=last[0][:300])

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--group', default='quick', choices=['compact','quick', 'standard', 'all', 'controls', 'second', 'parts']); ap.add_argument('--only', nargs='+', help='job names, separated by commas or spaces'); ap.add_argument('--list', action='store_true')
    ap.add_argument('--procs', type=int, default=2, help='worker processes for verify_blocks (memory grows with it)'); ap.add_argument('--timeout', type=int, default=6 * 3600); ap.add_argument('--no-download', action='store_true'); a = ap.parse_args()
    jobs = json.loads((ROOT / 'scripts' / 'jobs.json').read_text())['jobs']; ids = [j['id'] for j in jobs]; whole = [j['id'] for j in jobs if j['kind'] != 'part']
    if a.only:
        pick = [i for part in a.only for i in part.split(',') if i]; unknown = set(pick) - set(ids)
        if unknown: raise SystemExit(f'unknown job: {sorted(unknown)}')
    else: pick = {'compact': COMPACT,'quick': QUICK, 'all': whole, 'standard': [i for i in whole if i not in LONG], 'parts': [i for i in ids if i not in whole], 'controls': [j['id'] for j in jobs if j['kind'] == 'control'], 'second': [j['id'] for j in jobs if j['kind'] == 'random']}[a.group]
    need = {j['needs'] for j in jobs if j['id'] in pick and 'needs' in j}; sel = [j for j in jobs if j['id'] in pick or j['id'] in need]
    if a.list:
        for j in sel: print(f"{j['id']:20} {j['kind']:8} {j['cert']}")
        return 0
    expected = sums(); LOGS.mkdir(parents=True, exist_ok=True)
    for name, h in expected.items():
        if name.startswith(('verifiers/', 'scripts/')) and sha256(ROOT / name) != h: raise SystemExit(f'REFUSED: {name} differs from SHA256SUMS')
    import importlib.metadata as md
    ver = {}
    for m in ('numpy', 'scipy', 'python-flint', 'numba'):
        try: ver[m] = md.version(m)
        except md.PackageNotFoundError: ver[m] = None
    env = dict(python=platform.python_version(), system=platform.platform(), machine=platform.machine(), cpus=os.cpu_count(), **ver); print(json.dumps(env)); res = []
    with tempfile.TemporaryDirectory() as tmp:
        for j in sel:
            failed = [r['id'] for r in res if r['id'] == j.get('needs') and r['result'] != 'as expected']
            if failed:
                print(j['id'], '\n  skipped, because it needs the output of', failed[0], flush=True)
                res.append(dict(id=j['id'], certificate=j['cert'], kind=j['kind'], result='skipped', exit_code=None, seconds=0, last_line='')); continue
            print(j['id'], flush=True); p = certificate(j['cert'], expected, not a.no_download); r = run(j, p, tmp, a); r['sha256'] = expected.get('certificates/' + j['cert']) or expected.get('release:' + j['cert']); res.append(r)
            print(f"  {r['result']} ({r['kind']}, {r['seconds']} s): {r['last_line'][:160]}", flush=True)
    bad = [r['id'] for r in res if r['result'] != 'as expected']
    (LOGS / 'summary.json').write_text(json.dumps(dict(environment=env, results=res), indent=1), encoding='utf-8')
    count = lambda k: f"{sum(r['kind'] == k and r['result'] == 'as expected' for r in res)}/{sum(r['kind'] == k for r in res)}"
    print(f"\nexact checks {count('exact')}, random-point checks {count('random')}, rejected controls {count('control')}, parts {count('part')}"); print('ALL SELECTED JOBS AS EXPECTED' if not bad else f'NOT AS EXPECTED: {bad}')
    return 1 if bad else 0

if __name__ == '__main__': sys.exit(main())
