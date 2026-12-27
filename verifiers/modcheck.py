"""Independent re-check of the block certificates for (3,2,1) and (3,3,1).
Own code: numpy only, no FLINT, no import from the project.  Only the file format is shared.
Identities (1)-(4) are evaluated modulo a prime p ~ 2^26 at every point of the S_n-orbit of a random point of F_p^dim.
This is a probabilistic check of the polynomial identities (Schwartz-Zippel), not a proof over Q.
Module relations and characters are checked exactly; Gram positivity in floating point with a margin.
Usage: modcheck.py cert.json.gz prime_index seed workers [tamper]"""
import sys, json, gzip, time, itertools
from fractions import Fraction as Q
from multiprocessing import get_context
import numpy as np
PR = [67108859, 67108837, 67108819]
fn, pi, seed, NW = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
tamper = sys.argv[5] if len(sys.argv) > 5 else None
p = PR[pi]; assert all(p % q for q in range(2, 8200))
C = json.load(gzip.open(fn, 'rt')); mu = tuple(C['mu']); n = sum(mu); t0 = time.time()
if tamper == 'gram': g = next(b for b in C['blocks'] if b['kind'] == 'S')['gram_lower']; g[-1][-1] = str(Q(g[-1][-1]) + Q(1, 10**40))
if tamper == 'y': r = C['y'][-1]['coef'][0]; r[0] = str(Q(r[0]) + Q(1, 10**40))
def md(z):
    z = Q(z); assert z.denominator % p; return z.numerator % p * pow(z.denominator, -1, p) % p
mat = lambda M: np.array([[md(z) for z in r] for r in M], dtype=np.int64)
G = [mat(g) for g in C['gens']]; h = np.array([md(z) for z in C['h']], dtype=np.int64); D = len(h)
A = [mat(g) for g in C['gensE']]; hE = np.array([md(z) for z in C['hE']], dtype=np.int64); pE = len(hE)
M3 = np.array(C['monomials3']); M2 = np.array(C['monomials2'])
one = [np.ones((1, 1), dtype=np.int64)] * (n - 1)
mm = lambda a, b: (a @ b) % p     # inner dimension < 2048 and entries < 2^26: no int64 overflow
def orbit():
    x = np.random.default_rng(seed).integers(0, p, D); pts = [x]; ix = {tuple(x): 0}; i = 0; perm = [[] for _ in G]
    while i < len(pts):
        for s, g in enumerate(G):
            y = mm(g, pts[i]); k = tuple(y)
            if k not in ix: ix[k] = len(pts); pts.append(y)
            perm[s].append(ix[k])
        i += 1
    return np.array(pts), [np.array(q) for q in perm]
X, PERM = orbit(); NO = len(X)
def syt(lam):
    if sum(lam) == 0: return [()]
    o = []
    for i in range(len(lam)):
        if lam[i] > (lam[i + 1] if i + 1 < len(lam) else 0):
            l = list(lam); l[i] -= 1
            while l and l[-1] == 0: l.pop()
            o += [t + (i,) for t in syt(tuple(l))]
    return o
PHI = {}
def phi(d):
    if d not in PHI:
        M = M3 if d == 3 else M2; v = X[:, M[:, 0]]
        for j in range(1, d): v = v * X[:, M[:, j]] % p
        PHI[d] = v
    return PHI[d]
def first(B, comps, d):
    """values (points, basis index, component) of the stored polynomials"""
    F = phi(d); NN = F.shape[1]; m = len(B['v']); out = np.zeros((NO, m, comps), dtype=np.int64); di = pow(int(B['den']), -1, p)
    for j, v in enumerate(B['v']):
        by = {}
        for k, z in v.items(): by.setdefault(int(k) // NN, []).append((int(k) % NN, int(z) * di % p))
        for a, l in by.items():
            idx = np.array([k for k, _ in l]); out[:, j, a] = mm(F[:, idx], np.array([z for _, z in l], dtype=np.int64))
    return out
def family(lam, F0, Ag, shift=0):
    """f_{sT}(x) = Ag_s f_T(s x) - f_T(x)/r ; yields all (1/h_T, f_T)"""
    T0 = syt(lam)[0]; f = {T0: F0.astype(np.int32)}; w = {T0: Q(1)}; todo = [T0]
    for t in todo:
        c = [t[:i].count(t[i]) - t[i] for i in range(len(t))]
        for i in range(len(t) - 1):
            r = c[i + 1] - c[i]
            if abs(r) > 1:
                u = list(t); u[i], u[i + 1] = u[i + 1], u[i]; u = tuple(u)
                if u not in f:
                    a = mm(f[t][PERM[shift + i]].astype(np.int64), Ag[shift + i].T)
                    f[u] = ((a - f[t].astype(np.int64) * md(Q(1, r))) % p).astype(np.int32); w[u] = w[t] * (1 - Q(1, r * r)); todo.append(u)
    assert len(f) == len(syt(lam)) and all(z > 0 for z in w.values())
    return ((w[t], md(1 / w[t]), f[t].astype(np.int64)) for t in f)   # lazy: keeps memory low
def gram(L):
    m = len(L); M = [[Q(L[max(i, j)][min(i, j)]) for j in range(m)] for i in range(m)]
    s = [float(M[i][i]) ** -.5 for i in range(m)]
    F = np.array([[float(M[i][j]) * s[i] * s[j] for j in range(m)] for i in range(m)])
    return mat(M), float(np.linalg.eigvalsh(F)[0])
def job(a):
    kind, i = a
    if kind == 'y':
        b = C['y'][i]; lam = tuple(b['shape']); P = [c for c in C['blocks'] if c['kind'] == 'P' and tuple(c['shape']) == lam]; assert len(P) == 1
        Y = family(lam, first(b['basisV2'], D, 2), G); F = family(lam, first(P[0]['basis'], 1, 3), one); cf = mat(b['coef']); o = np.zeros((NO, D), dtype=np.int64)
        for (w, wi, y), (w2, _, f) in zip(Y, F):
            assert w == w2; c = mm(f[:, :, 0], cf.T); o = (o + wi * ((y * c[:, :, None] % p).sum(1) % p)) % p
        return 'y', o, None
    b = C['blocks'][i]; lam = tuple(b['shape']); k = b['kind']; Gm, ev = gram(b['gram_lower']); assert sum(lam) == (n - 2 if k == 'H' else n)
    nc = pE if k == 'S' else 1; o = np.zeros((NO, nc, nc), dtype=np.int64)
    for w, wi, v in family(lam, first(b['basis'], nc, 3), A if k == 'S' else one, 2 if k == 'H' else 0):
        vt = v.transpose(0, 2, 1); o = (o + wi * mm(mm(vt, Gm), v)) % p
    return k, o, ev
def exact_modules():
    def ex(g): return [[Q(z) for z in r] for r in g]
    def mul(a, b): return [[sum((a[i][k] * b[k][j] for k in range(len(b)) if a[i][k] and b[k][j]), Q(0)) for j in range(len(b))] for i in range(len(a))]
    def semi(lam):
        T = syt(lam); ix = {t: i for i, t in enumerate(T)}; out = []
        for i in range(n - 1):
            M = [[Q(0)] * len(T) for _ in T]
            for t in T:
                c = [t[:q].count(t[q]) - t[q] for q in range(n)]; r = c[i + 1] - c[i]; M[ix[t]][ix[t]] = Q(1, r)
                if abs(r) > 1: u = list(t); u[i], u[i + 1] = u[i + 1], u[i]; M[ix[tuple(u)]][ix[t]] = Q(1) if r < 0 else 1 - Q(1, r * r)
            out.append(M)
        return out
    def parts(n, m):
        if n == 0: yield (); return
        for k in range(min(n, m), 0, -1):
            for r in parts(n - k, k): yield (k,) + r
    def tr(g, cl):
        N = len(g[0]); M = [[Q(int(i == j)) for j in range(N)] for i in range(N)]; pos = 0
        for l in cl:
            for i in range(pos, pos + l - 1): M = mul(M, g[i])
            pos += l
        return sum(M[i][i] for i in range(N))
    for gens, hh, lam in ((C['gens'], C['h'], mu), (C['gensE'], C['hE'], (n - 1, 1))):
        g = [ex(z) for z in gens]; hh = [Q(z) for z in hh]; N = len(hh); I = [[Q(int(i == j)) for j in range(N)] for i in range(N)]; assert len(g) == n - 1 and min(hh) > 0
        for i in range(n - 1):
            assert mul(g[i], g[i]) == I and all(hh[a] * g[i][a][b] == hh[b] * g[i][b][a] for a in range(N) for b in range(N))
            for j in range(i + 1, n - 1): assert mul(mul(g[i], g[j]), g[i]) == mul(mul(g[j], g[i]), g[j]) if j == i + 1 else mul(g[i], g[j]) == mul(g[j], g[i])
        s = semi(lam); assert all(tr(g, cl) == tr(s, cl) for cl in parts(n, n))
if __name__ == '__main__':
    import math
    assert NO == math.factorial(n) and Q(C['constant']) == 2 and Q(C['eta']) > 0 and C['d'] == 3
    exact_modules(); print(fn[-16:], 'p', p, 'seed', seed, 'tamper', tamper, '| (0) relations, invariant forms, characters exact OK, orbit', NO, '%.0fs' % (time.time() - t0), flush=True)
    jobs = [('y', i) for i in range(len(C['y']))] + [('b', i) for i in range(len(C['blocks']))]
    jobs.sort(key=lambda a: -(99 if a[0] == 'y' else len(C['blocks'][a[1]]['basis']['v']) * (6 if C['blocks'][a[1]]['kind'] == 'S' else 1)))
    tot = {k: 0 for k in 'ySTHP'}; evs = []
    with get_context('spawn').Pool(NW) as pool:
        for k, o, ev in pool.imap_unordered(job, jobs, chunksize=1):
            tot[k] = (tot[k] + o) % p
            if ev is not None: evs.append(ev)
    y, S = tot['y'], tot['S']; T, H, P = (tot[k][:, 0, 0] for k in 'THP')
    yx = ((y * h % p) * X % p).sum(1) % p; r2 = ((X * X % p) * h % p).sum(1) % p; r6 = r2 * r2 % p * r2 % p
    trS = sum(int(hE[a]) * S[:, a, a] % p for a in range(pE)) % p
    Zx = (X - mm(X, G[0].T)) % p; yz = ((y * h % p) * Zx % p).sum(1) % p
    B = (np.eye(pE, dtype=np.int64) - A[0]) % p; tB = sum(int(hE[a]) * int(B[a, b]) % p * S[:, b, a] % p for a in range(pE) for b in range(pE)) % p
    res = {'(1)': int(((yx - md(C['eta']) * r6 - P) % p != 0).sum()), '(2)': int(((trS - 2 * yx - T) % p != 0).sum()), '(3)': int(((yz - tB - H) % p != 0).sum()),
           '(4)y': int(sum((y[PERM[s]] != mm(y, G[s].T)).any(1).sum() for s in range(n - 1))),
           '(4)S': int(sum((S[PERM[s]] != mm(mm(A[s], S), A[s].T)).any((1, 2)).sum() for s in range(n - 1)))}
    print('failing points per identity:', res, '| blocks', len(evs), 'min eigenvalue of unit-diagonal scaled Gram [float]: %.3e' % min(evs), '| nonzero values:', int((yx != 0).sum()), int((yz != 0).sum()), '%.0fs' % (time.time() - t0))
    print('PASS' if not any(res.values()) and min(evs) > 1e-9 else 'FAIL')
