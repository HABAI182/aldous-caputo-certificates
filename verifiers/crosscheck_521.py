#!/usr/bin/env python3
"""Second check, by a different route. Rebuilds S(x) and y(x) by averaging over all 40320 permutations (Schur orthogonality), using only the
first-tableau covariants of the certificate, and compares m, tr S - m, P_2..P_5 with the coefficients dumped by verify_521.py at random
points modulo p = 2^31-1. L_[k] is applied as an explicit average over Sym([k]). Each point catches a wrong coefficient list with
probability at least 1 - 4/p. Usage: python3 crosscheck_521.py cert_5_2_1.json.gz dump.npz [points] [seed]"""
import sys, gzip, json, itertools, time
from fractions import Fraction as Q
import numpy as np
p = 2**31 - 1; t0 = time.time(); C = json.loads(gzip.decompress(open(sys.argv[1], 'rb').read())); Z = np.load(sys.argv[2])
npt = int(sys.argv[3]) if len(sys.argv) > 3 else 2; rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else None)
f = lambda x: (lambda q: q.numerator % p * pow(q.denominator, -1, p) % p)(Q(x))
def tab(lam):       # tableaux in the certificate's order
    if sum(lam) == 0: return [()]
    return [t + (i,) for i in range(len(lam)) if lam[i] > (lam[i + 1] if i + 1 < len(lam) else 0) for t in tab(tuple(lam[:i]) + (lam[i] - 1,) + tuple(lam[i + 1:]))]
def rep(lam):       # seminormal matrices of s_1..s_7 mod p, dense, and the norms as fractions (from the axial distance formula)
    T = tab(lam); ix = {t: k for k, t in enumerate(T)}; G = []; c = lambda t, q: t[:q].count(t[q]) - t[q]
    for i in range(7):
        A = np.zeros((len(T),) * 2, dtype=np.int64)
        for k, t in enumerate(T):
            r = c(t, i + 1) - c(t, i); A[k, k] = f(Q(1, r)); s = list(t); s[i], s[i + 1] = s[i + 1], s[i]
            if tuple(s) in ix and tuple(s) != t: A[ix[tuple(s)], k] = f(Q(1) if r > 0 else 1 - Q(1, r * r))
        G.append(A)
    # norms: solve A^T H A = H along edges
    h = [None] * len(T); h[0] = 1; st = [0]
    while st:
        k = st.pop()
        for A in G:
            for j in np.nonzero(A[:, k])[0]:
                if j != k and h[j] is None: h[j] = h[k] * int(A[k, j]) * pow(int(A[j, k]), -1, p) % p; st.append(int(j))
    return T, G, np.array(h, dtype=np.int64)
def mm(A, B):       # product mod p without overflow
    A = np.asarray(A); lo = A & 0xffff; hi = A >> 16
    def part(X):
        o = np.zeros((X.shape[0], B.shape[1]), dtype=np.int64)
        for s in range(0, B.shape[0], 1024): o = (o + X[:, s:s + 1024] @ (B[s:s + 1024] & 0xffff) % p + (X[:, s:s + 1024] @ (B[s:s + 1024] >> 16) % p << 16)) % p
        return o
    return (part(lo) + (part(hi) << 16)) % p
TV, GV, hV = rep((5, 2, 1)); TS, GS, hS = rep((7, 1)); D = 64
def orbit(x):       # g^{-1} x and the matrices of g on V_(7,1) for all g, by cosets g = (product of coset representatives)
    X = x[None, :]; R = np.eye(7, dtype=np.int64)[None]
    # S_m = union over j of S_{m-1} * (s_{m-1} ... s_j)
    for m in range(2, 9):
        XX = [X]; RR = [R]; X1, R1 = X, R
        for i in range(m - 2, -1, -1):          # g -> g s_i : g^{-1} x -> s_i g^{-1} x
            X1 = mm(X1, GV[i].T); R1 = np.stack([mm(R1[:, a], GS[i]) for a in range(7)], 1); XX.append(X1); RR.append(R1)
        X = np.concatenate(XX); R = np.concatenate(RR)
    return X, R
def evalq(rows, X, comp):   # quadratic polynomial with sparse coefficients at many points
    o = np.zeros(len(X), dtype=np.int64)
    for j, a, b, n, d in rows:
        if j == comp: o = (o + X[:, a] * X[:, b] % p * f(Q(n, d))) % p
    return o
def polar(rows, X, V):
    o = np.zeros(len(X), dtype=np.int64); half = pow(2, -1, p)
    for j, a, b, n, d in rows: o = (o + (X[:, a] * V[:, b] % p + X[:, b] * V[:, a] % p) % p * f(Q(n, d) / 2)) % p
    return o
def reynolds(G, v, k):      # average of v over Sym([k])
    w = v[None, :]
    for m in range(2, k + 1):
        L = [w]; c = w
        for i in range(m - 2, -1, -1): c = mm(c, G[i].T); L.append(c)
        w = np.concatenate(L)
    return w.sum(0) % p * pow(len(w), -1, p) % p
inv = pow(40320, -1, p); ok = True
for pt in range(npt):
    x = rng.integers(0, p, size=D); X, R = orbit(x); assert len(X) == 40320
    S = np.zeros((7, 7), dtype=object)
    for blk in C['S']:
        dl = len(tab(tuple(blk['lambda']))); W = []
        for w in blk['w']:
            v = np.stack([evalq(w, X, j) for j in range(7)], 1); g = np.zeros_like(v)   # (g w)(x) = g w(g^{-1} x)
            for j in range(7): g = (g + R[:, :, j] * v[:, j:j + 1]) % p
            W.append(g)
        for a, wa in enumerate(W):
            for b, wb in enumerate(W):
                q = f(blk['Q'][a][b]) * dl * inv % p
                for i in range(7):
                    for j in range(7): S[i, j] = (S[i, j] + int((wa[:, i] * wb[:, j] % p).sum()) * q) % p
    lin = {}; nx = int((hV * (x * x % p) % p).sum() % p); vals = {}
    std = [np.eye(7, dtype=np.int64)[j] for j in range(7)]
    for k in (8, 2, 3, 4, 5):
        lx = x if k == 8 else (x - reynolds(GV, x, k)) % p; Vg = orbit(lx)[0]; yv = 0
        for blk in C['y']:
            dl = len(tab(tuple(blk['lambda']))); F = [evalq(r, X, 0) for r in blk['f']]; PF = [polar(r, X, Vg) for r in blk['f']]
            for a in range(len(F)):
                for b in range(len(F)): yv = (yv + int((F[a] * PF[b] % p).sum()) * f(blk['c'][a][b]) * dl * inv) % p
        # tr(S L_[k]) = sum_{ij} S_ij <v_i, L_[k] v_j>
        LL = [std[j] if k == 8 else (std[j] - reynolds(GS, std[j], k)) % p for j in range(7)]
        tr = sum(S[i, j] * int(hS[i]) * int(LL[j][i]) for i in range(7) for j in range(7)) % p
        a = (nx * int((hV * (x * lx % p) % p).sum() % p) + yv) % p
        if k == 8: vals['m'] = a; vals['tr'] = (tr - a) % p
        else: vals['k%d' % k] = (a - tr) % p
    Mn = Z['mon']; mv = x[Mn[:, 0]] * x[Mn[:, 1]] % p * (x[Mn[:, 2]] * x[Mn[:, 3]] % p) % p
    for nm, v in vals.items():
        e = int((Z[nm] * mv % p).sum() % p); good = e == int(v); ok &= good; print('point', pt, nm, 'equal' if good else 'DIFFERENT', flush=True)
    print('%.0fs' % (time.time() - t0), flush=True)
print('CROSS-CHECK', 'PASSED' if ok else 'FAILED'); sys.exit(0 if ok else 1)
