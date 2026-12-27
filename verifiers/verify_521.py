#!/usr/bin/env python3
"""Exact verifier for a stationary certificate (free cubic multiplier), shape (5,2,1), n = 8.
Usage: python3 -I verify_521.py cert_5_2_1.json.gz [dump.npz]
The optional dump holds the exact quartic coefficients modulo 2^31-1 for crosscheck_521.py; it plays no part in the verdict.
Needs numpy and python-flint. Every decision is made in integer or rational arithmetic; no floating point, no randomness,
no modular shortcut. Prints ACCEPTED only if every check passes. See README.md for the statement and the proof."""
import sys, gzip, json, base64, hashlib, time
from fractions import Fraction as Q
from math import lcm, gcd, comb
import numpy as np
from flint import fmpz_mat

t0 = time.time()
def log(*a): print('[%6.1fs]' % (time.time() - t0), *a, flush=True)
def need(c, msg):
    if not c:
        log('FAILED:', msg); print('REJECTED'); sys.exit(1)
N = 8; MU = (5, 2, 1); KS = (2, 3, 4, 5)

# ---------------------------------------------------------------- 1. Young's seminormal form
def syts(lam):
    """standard tableaux as tuples: entry p+1 lies in row t[p]"""
    if not lam: return [()]
    out = []
    for i in range(len(lam)):
        if lam[i] > (lam[i + 1] if i + 1 < len(lam) else 0):
            l = list(lam); l[i] -= 1
            while l and l[-1] == 0: l.pop()
            out += [t + (i,) for t in syts(tuple(l))]
    return out
def content(t, p): return t[:p].count(t[p]) - t[p]
def hook_dim(lam):
    col = [sum(1 for r in lam if r > c) for c in range(lam[0])]; p = 1
    for i, r in enumerate(lam):
        for c in range(r): p *= r - c + col[c] - i - 1
    f = 1
    for i in range(2, sum(lam) + 1): f *= i
    return f // p
def module(lam):
    """s_i v_t = d[t] v_t + e[t] v_{u[t]}  (s_i = (i+1,i+2), i = 0..6);  h[t] = <v_t, v_t>"""
    T = syts(lam); ix = {t: k for k, t in enumerate(T)}; G = []
    for i in range(N - 1):
        d, u, e = [], [], []
        for k, t in enumerate(T):
            r = content(t, i + 1) - content(t, i); s = list(t); s[i], s[i + 1] = s[i + 1], s[i]; s = tuple(s)
            d.append(Q(1, r))
            if s in ix and s != t: u.append(ix[s]); e.append(Q(1) if r > 0 else 1 - Q(1, r * r))
            else: u.append(k); e.append(Q(0))
        G.append((d, u, e))
    h = {0: Q(1)}; q = [0]
    while q:
        k = q.pop()
        for d, u, e in G:
            j = u[k]
            if j != k and j not in h: h[j] = h[k] * e[j] / e[k]; q.append(j)
    h = [h[k] for k in range(len(T))]
    check_module(lam, T, G, h); return T, G, h
def app(g, v):
    """generator applied to a sparse coordinate vector {t: value}"""
    d, u, e = g; o = {}
    for t, c in v.items():
        o[t] = o.get(t, 0) + c * d[t]
        if e[t]: o[u[t]] = o.get(u[t], 0) + c * e[t]
    return {t: c for t, c in o.items() if c}
def check_module(lam, T, G, h):
    n = len(T); need(n == hook_dim(lam), 'dimension'); need(all(x > 0 for x in h), 'form positive')
    for k in range(n):
        b = {k: Q(1)}
        for i in range(N - 1):
            need(app(G[i], app(G[i], b)) == b, 's_i^2 = 1')
            for j in range(i + 1, N - 1):
                x = app(G[i], app(G[j], b)); y = app(G[j], app(G[i], b))
                if j == i + 1: x = app(G[j], x); y = app(G[i], y)
                need(x == y, 'braid relations')
            d, u, e = G[i]                      # <s v_k, v_j> = <v_k, s v_j>
            need(e[k] * h[u[k]] == e[u[k]] * h[k] if u[k] != k else e[k] == 0, 'form invariant')
        # Jucys-Murphy elements J_m = sum_{i<m} (i m) act by contents; this identifies the module
        for m in range(1, N):
            tot = {}
            for i in range(m):                   # (i+1, m+1) = s_{m-1}...s_{i+1} s_i s_{i+1}...s_{m-1}
                v = b
                for s in list(range(m - 1, i, -1)) + [i] + list(range(i + 1, m)): v = app(G[s], v)
                for t, c in v.items(): tot[t] = tot.get(t, 0) + c
            tot = {t: c for t, c in tot.items() if c}; c = content(T[k], m)
            need(tot == ({k: Q(c)} if c else {}), 'Jucys-Murphy contents')
def fixed(t, k): return all(r == 0 for r in t[:k])
# The Reynolds operator of Sym([k]) is prod_{m=2..k} (1 + J_m)/m. On v_t it is prod (1 + content)/m = 1 if 1..k lie in the
# first row and 0 otherwise. Hence L_[k] = 1 - Reynolds is diagonal: 0 on fixed(t,k), 1 on the other tableaux.

# ---------------------------------------------------------------- 2. load
raw = open(sys.argv[1], 'rb').read(); log('SHA-256', hashlib.sha256(raw).hexdigest(), 'bytes', len(raw))
C = json.loads(gzip.decompress(raw)); need(tuple(C['shape']) == MU and C['n'] == N, 'shape')
TV, GV, hV = module(MU); TS, GS, hS = module((7, 1)); D = len(TV); need(D == 64, 'dim 64')
MON = [(a, b) for a in range(D) for b in range(a, D)]; IX = {m: i for i, m in enumerate(MON)}; M = len(MON)
IA = np.array([a for a, _ in MON]); IB = np.array([b for _, b in MON])
log('1 OK modules V_(5,2,1) and V_(7,1): Coxeter relations, invariant form, Jucys-Murphy contents')

# action (g f)(x) = f(g^-1 x) of s_i on quadratic coefficient vectors, as four scatter maps with one common denominator
QACT = []
for d, u, e in GV:
    den = lcm(*[x.denominator for x in d + e]); dn = [int(x * den) for x in d]; en = [int(x * den) for x in e]; terms = []
    # x_a(s x) = d[a] x_a + e[u[a]] x_{u[a]}
    for pa in (0, 1):
        for pb in (0, 1):
            tgt = np.empty(M, dtype=np.int64); co = np.empty(M, dtype=object)
            for j, (a, b) in enumerate(MON):
                ka, ca = (u[a], en[u[a]] if u[a] != a else 0) if pa else (a, dn[a])
                kb, cb = (u[b], en[u[b]] if u[b] != b else 0) if pb else (b, dn[b])
                tgt[j] = IX[(ka, kb) if ka <= kb else (kb, ka)]; co[j] = ca * cb
            nz = np.nonzero(co != 0)[0]; terms.append((nz, tgt[nz], co[nz]))
    QACT.append((den * den, terms))
def qact(i, F):
    """F: object array (..., M) of integers; returns den * (s_i F), den"""
    den, terms = QACT[i]; o = np.zeros(F.shape, dtype=object)
    for src, tgt, co in terms: np.add.at(o, (Ellipsis, tgt), F[..., src] * co)
    return o, den
def family(lam, rows, p):
    """rows: covariants given by the component of the first tableau, sparse [[j, a, b, num, den], ...] (j = std index, 0 if p = 1).
    Returns integers W[T][r, j, monomial], common denominator, h; checks s_i W_T = d W_T + e W_u for all i and T."""
    T, G, h = module(lam); r = len(rows); L = lcm(*[z[4] for w in rows for z in w])
    W0 = np.zeros((r, p, M), dtype=object)
    for i, w in enumerate(rows):
        for j, a, b, num, den in w: W0[i, j, IX[a, b]] += num * (L // den)
    def act(i, W):
        o, den = qact(i, W)
        if p == 1: return o, den
        d, u, e = GS[i]; dn = lcm(*[x.denominator for x in d + e]); q = np.zeros(o.shape, dtype=object)
        for t in range(p):
            q[:, t] += o[:, t] * int(d[t] * dn)
            if e[t]: q[:, u[t]] += o[:, t] * int(e[t] * dn)
        return q, den * dn
    W = {0: (W0, L)}; q = [0]
    def norm(A, den):
        g = den
        for x in A[A != 0]:
            g = gcd(g, int(x))
            if g == 1: break
        return (A // g, den // g) if g > 1 else (A, den)
    while q:
        t = q.pop()
        for i, (d, u, e) in enumerate(G):
            if u[t] != t and u[t] not in W:
                A, den = act(i, W[t][0]); B, L1 = W[t]      # W_u = (s W_t - d W_t)/e
                k = lcm(d[t].denominator, den); X = A * (k // den) - B * int(d[t] * k); f = 1 / e[t]
                W[u[t]] = norm(X * f.numerator, L1 * k * f.denominator); q.append(u[t])
    need(len(W) == len(T), 'connected')
    for i, (d, u, e) in enumerate(G):
        for t in range(len(T)):
            A, den = act(i, W[t][0]); B, L1 = W[t]; E, L2 = W[u[t]]   # A/(den L1) = d B/L1 + e E/L2
            k = lcm(d[t].denominator, e[t].denominator)
            need(np.array_equal(A * (k * L2), B * (int(d[t] * k) * den * L2) + E * (int(e[t] * k) * den * L1)), 'intertwining %s %d %d' % (lam, i, t))
    return [W[t] for t in range(len(T))], h
def mat(A): return [[Q(s) for s in r] for r in A]
def posdef(A):
    A = [r[:] for r in A]; n = len(A); need(all(A[i][j] == A[j][i] for i in range(n) for j in range(n)), 'symmetric')
    for k in range(n):
        if A[k][k] <= 0: return False
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            for j in range(k, n): A[i][j] -= f * A[k][j]
    return True

# ---------------------------------------------------------------- 3. Gram matrices of sigma_k and of the multiplier
def fz(A): return fmpz_mat([[int(x) for x in r] for r in A])
class Acc:
    """sum of integer matrices with denominators"""
    def __init__(s): s.A = None; s.d = 1
    def add(s, A, d):
        if s.A is None: s.A, s.d = A, d; return
        k = lcm(s.d, d); s.A = s.A * (k // s.d) + A * (k // d); s.d = k
SG = [Acc() for _ in range(7)]                    # SG[j]: Gram of hS_j * S_jj
nident = 0
for blk in C['S']:
    lam = tuple(blk['lambda']); Qm = mat(blk['Q']); need(posdef(Qm), 'Q positive definite'); W, h = family(lam, blk['w'], 7); r = len(Qm); nident += 7 * len(W) * r
    qd = lcm(*[x.denominator for z in Qm for x in z]); Qi = [[int(x * qd) for x in z] for z in Qm]; L = lcm(*[w[1] for w in W])
    hd = lcm(*[(1 / x).denominator for x in h])
    for j in range(7):
        A = np.concatenate([w[0][:, j] * (L // w[1]) for w in W])
        rows = []
        for w, x in zip(W, h):
            Z = w[0][:, j] * (L // w[1]); s = int(hd / x)
            for a in range(r):
                o = np.zeros(M, dtype=object)
                for c in range(r): o = o + Z[c] * (Qi[a][c] * s)
                rows.append(o)
        G = fz(A).transpose() * fz(rows)
        SG[j].add(G * hS[j].numerator, L * L * qd * hd * hS[j].denominator)
    log('  S block', lam, 'multiplicity', r, 'OK')
KG = Acc()                                        # <y(x), v> = sum KG[p][q] mon_p(x) polar_q(x, v)
for blk in C['y']:
    lam = tuple(blk['lambda']); Cm = mat(blk['c']); W, h = family(lam, blk['f'], 1); r = len(Cm); nident += 7 * len(W) * r
    qd = lcm(*[x.denominator for z in Cm for x in z]); Ci = [[int(x * qd) for x in z] for z in Cm]; L = lcm(*[w[1] for w in W]); hd = lcm(*[(1 / x).denominator for x in h])
    A = np.concatenate([w[0][:, 0] * (L // w[1]) for w in W]); rows = []
    for w, x in zip(W, h):
        Z = w[0][:, 0] * (L // w[1]); s = int(hd / x)
        for a in range(r):
            o = np.zeros(M, dtype=object)
            for c in range(r): o = o + Z[c] * (Ci[a][c] * s)
            rows.append(o)
    KG.add(fz(A).transpose() * fz(rows), L * L * qd * hd)
    log('  y block', lam, 'multiplicity', r, 'OK')
log('2 OK', nident, 'intertwining identities; all Q blocks positive definite')
def tolist(A): return np.array([[int(x) for x in r] for r in A.table()], dtype=object)

# ---------------------------------------------------------------- 4. quartic coefficients
s4 = np.sort(np.stack([np.repeat(IA[:, None], M, 1), np.repeat(IB[:, None], M, 1), np.repeat(IA[None], M, 0), np.repeat(IB[None], M, 0)], -1).astype(np.int16), axis=-1).astype(np.int64)
code = ((s4[..., 0] * D + s4[..., 1]) * D + s4[..., 2]) * D + s4[..., 3]; del s4
QC, inv = np.unique(code.ravel(), return_inverse=True); inv = inv.reshape(M, M); del code
need(len(QC) == comb(D + 3, 4), 'number of quartic monomials'); Q4 = np.stack([QC // D**3, QC // D**2 % D, QC // D % D, QC % D], 1)
def quartic(A):
    """coefficients of sum A[p][q] mon_p mon_q ; A integer object array"""
    o = np.zeros(len(QC), dtype=object); np.add.at(o, inv.ravel(), A.ravel()); return o
K = tolist(KG.A); Kd = KG.d; SJ = [(quartic(tolist(s.A)), s.d) for s in SG]; del SG
def lin(terms):
    d = lcm(*[x[1] for x in terms]); o = 0
    for A, e in terms: o = o + A * (d // e)
    return o, d
hd2 = lcm(*[x.denominator for x in hV]); hi = [int(x * hd2) for x in hV]
def norm_part(l):
    """|x|^2 <x, diag(l) x>"""
    A = np.zeros((M, M), dtype=object); sq = [IX[a, a] for a in range(D)]
    for a in range(D):
        for b in range(D): A[sq[a], sq[b]] = hi[a] * hi[b] * l[b]
    return quartic(A), hd2 * hd2
def ypart(l): return quartic(K * np.array([l[a] + l[b] for a, b in MON], dtype=object)[None]), 2 * Kd   # polar_q(x, diag(l) x) = (l_a + l_b)/2 x_a x_b
def neg(t): return (-t[0], t[1])
jent = [t.index(1) + 1 for t in TS]; need(sorted(jent) == list(range(2, 9)), 'std tableaux')
sigma = {k: lin([SJ[j] for j in range(7) if jent[j] <= k]) for k in (2, 3, 4, 5, 8)}
one = [1] * D; m = lin([norm_part(one), ypart(one)]); P = {'m': (m, [True] * D), 'tr': (lin([sigma[8], neg(m)]), [True] * D)}
for k in KS:
    l = [0 if fixed(t, k) else 1 for t in TV]; P['k%d' % k] = (lin([norm_part(l), ypart(l), neg(sigma[k])]), [bool(x) for x in l])
log('3 OK exact coefficients of m, tr S - m and P_2, ..., P_5 on', len(QC), 'quartic monomials')

if len(sys.argv) > 2:
    p_ = 2**31 - 1; np.savez_compressed(sys.argv[2], mon=Q4, **{k: np.array([int(x) % p_ * pow(d % p_, -1, p_) % p_ for x in c], dtype=np.int64) for k, ((c, d), _) in P.items()})

# ---------------------------------------------------------------- 5. each quartic = |B D mon|^2 + delta |D mon|^2 + r,  r dominated
DS = np.array(C['scale'], dtype=object); need(len(DS) == M and all(x > 0 for x in DS), 'scale'); DB = C['scale_bits']; SB = C['B_bits']
def unpack(s, n):
    a = np.frombuffer(base64.b64decode(s), dtype=np.uint8).reshape(-1, 4 if C['B_bytes'] == 4 else 3); need(len(a) == n * (n + 1) // 2, 'B size'); a = a.astype(np.int64)
    v = a[:, 0] + (a[:, 1] << 8) + (a[:, 2] << 16); v = np.where(v >= 1 << 23, v - (1 << 24), v); B = np.zeros((n, n), dtype=np.int64); B[np.triu_indices(n)] = v; return B
need(C['B_bytes'] == 3, 'format')
for name, ((c, den), act) in P.items():
    act = np.array(act); keep = np.nonzero(act[IA] | act[IB])[0]; n = len(keep); g = C['gram'][name]; B = unpack(g['B'], n); dl = Q(g['delta']); need(dl > 0, 'delta')
    need(int(np.abs(B).max()) ** 2 * n < 2**62, 'no overflow')
    G = np.zeros((n, n), dtype=np.int64)
    for s in range(0, n, 128): G += B[s:s + 128].T @ B[s:s + 128]     # exact in int64
    # |B D mon|^2 + delta |D mon|^2 with denominator 4^(SB+DB) * dl.denominator
    ds = DS[keep]; A = (G.astype(object) * ds[:, None] * ds[None]) * dl.denominator; A[np.arange(n), np.arange(n)] += ds * ds * (dl.numerator * 4**SB); d1 = 4**(SB + DB) * dl.denominator
    q = np.zeros(len(QC), dtype=object); np.add.at(q, inv[np.ix_(keep, keep)].ravel(), A.ravel()); del A, G
    k = lcm(den, d1); r = c * (k // den) - q * (k // d1); nz = np.nonzero(r != 0)[0]
    # assign x_a x_b x_c x_d (active variables first) to the pair (z1 z3)(z2 z4)
    z = Q4[nz]; order = np.argsort(~act[z], axis=1, kind='stable'); z = np.take_along_axis(z, order, 1)
    need(bool(np.all(act[z[:, 1]])), name + ': residual only on monomials with at least two active variables')
    pi = np.full((D, D), -1); pi[IA, IB] = np.arange(M); pi[IB, IA] = np.arange(M); pos = np.full(M, -1); pos[keep] = np.arange(n)
    p1 = pos[pi[z[:, 0], z[:, 2]]]; p2 = pos[pi[z[:, 1], z[:, 3]]]; need(p1.min(initial=0) >= 0 and p2.min(initial=0) >= 0, 'assignment')
    # |r| mon_p mon_q <= |r| / (D_p D_q) * (X_p^2 + X_q^2)/2, X = D mon ; sums rounded up in units of 2^-90
    U = 90; num = np.abs(r[nz]) * (1 << (U + 2 * DB)); t = -((-num) // (2 * k * ds[p1] * ds[p2])); row = np.zeros(n, dtype=object); np.add.at(row, p1, t); np.add.at(row, p2, t)
    worst = Q(int(max(row)), 1 << U); need(worst < dl, name + ': diagonal dominance'); log('4 OK', name, 'monomials', n, 'residual terms', len(nz), 'worst row sum / delta = %.4f' % float(worst / dl))
print('ACCEPTED: lambda_min(L(w) on V_(5,2,1)) >= gap_RW(w) for all hyperedge weights w >= 0 on 8 points (by the proof in README.md)')
