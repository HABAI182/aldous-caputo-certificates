"""Second method for cert_221.json (Python standard library only, no code shared with verify_221.py).

verify_221.py expands all polynomials and compares coefficients.  This program never multiplies polynomials: it evaluates both sides of
every identity at random integer points in exact rational arithmetic.  The identities have degree 6 (y: degree 5) and the coordinates are
drawn from 2*10^6+1 values, so a false identity passes one point with probability at most 6/(2*10^6+1) (Schwartz-Zippel).
The modules, the characters (against the printed character table of S_5) and the signs of the weights are checked exactly.
usage: python check_221_points.py cert_221.json [points] [seed] [corrupt]"""
import json, random, sys
from fractions import Fraction as Q

C = json.load(open(sys.argv[1])); points = int(sys.argv[2]) if len(sys.argv) > 2 else 20; rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
if 'corrupt' in sys.argv:
    t = C['squares']['S'][0]; t[0] = str(Q(t[0]) * (1 + Q(1, 10**9))); print('control: one weight of S scaled by 1+1e-9')

def need(ok, what):
    if not ok: print('REJECTED:', what); sys.exit(1)

def matrix(g): return [[Q(z) for z in row] for row in g]
def act(g, v): return [sum(a * b for a, b in zip(row, v)) for row in g]
def times(a, b): return [list(r) for r in zip(*[act(a, col) for col in zip(*b)])]
def form(h, u, v): return sum(a * b * c for a, b, c in zip(h, u, v))

V, E = [matrix(g) for g in C['gens']], [matrix(g) for g in C['gensA']]; h, hE = [Q(z) for z in C['h']], [Q(z) for z in C['hA']]; eta = Q(C['eta'])
need(C['mu'] == [2, 2, 1] and C['d'] == 3 and eta > 0, 'header')
# class: (chi of (2,2,1), chi of (4,1))
TABLE = {(1, 1, 1, 1, 1): (5, 4), (2, 1, 1, 1): (-1, 2), (2, 2, 1): (1, 0), (3, 1, 1): (-1, 1), (3, 2): (-1, -1), (4, 1): (1, 0), (5,): (0, -1)}
for which, (gens, w) in enumerate(((V, h), (E, hE))):
    m = len(w); one = [[Q(i == j) for j in range(m)] for i in range(m)]; need(len(gens) == 4 and min(w) > 0, 'invariant form')
    for i, a in enumerate(gens):
        need(times(a, a) == one and all(w[r] * a[r][c] == w[c] * a[c][r] for r in range(m) for c in range(m)), 'generator')
        for j in range(i + 1, 4): need(times(a, times(gens[j], a)) == times(gens[j], times(a, gens[j])) if j == i + 1 else times(a, gens[j]) == times(gens[j], a), 'Coxeter relation')
    for cycle_type, values in TABLE.items():
        g, start = one, 0
        for length in cycle_type:
            for i in range(start, start + length - 1): g = times(g, gens[i])
            start += length
        need(sum(g[i][i] for i in range(m)) == values[which], 'character')
need(all(Q(c) > 0 for part in C['squares'].values() for c, _ in part), 'weight of a square')

monomials = C['monos']; N = len(monomials)
def cubic(coefficients, components, x):
    value = [Q(0)] * components
    for key, c in coefficients.items():
        a, b, d = monomials[int(key) % N]; value[int(key) // N] += Q(c) * x[a] * x[b] * x[d]
    return value
def squares(name, x): return sum(Q(c) * cubic(v, 1, x)[0]**2 for c, v in C['squares'][name])
def y(x):
    out = []
    for poly in C['y']:
        s = Q(0)
        for key, c in poly.items():
            t = Q(c)
            for i in key.split(','): t *= x[int(i)]
            s += t
        out.append(s)
    return out
def S(x):
    m = len(hE); out = [[Q(0)] * m for _ in range(m)]
    for c, v in C['squares']['S']:
        u = cubic(v, m, x); c = Q(c)
        for a in range(m):
            for b in range(m): out[a][b] += c * u[a] * u[b]
    return out

for p in range(points):
    x = [Q(rng.randint(-10**6, 10**6)) for _ in h]; yx, Sx = y(x), S(x); pairing = form(h, yx, x)
    need(pairing == eta * form(h, x, x)**3 + squares('P', x), f'identity (1) at point {p}')
    need(sum(w * Sx[a][a] for a, w in enumerate(hE)) - 2 * pairing == squares('T', x), f'identity (2) at point {p}')
    z = [a - b for a, b in zip(x, act(V[0], x))]
    trace = sum(hE[a] * ((a == b) - E[0][a][b]) * Sx[a][b] for a in range(len(hE)) for b in range(len(hE)))
    need(form(h, yx, z) - trace == squares('H', x), f'identity (3) at point {p}')
    for g, e in zip(V, E):
        gx = act(g, x); need(y(gx) == act(g, yx), f'equivariance of y at point {p}')
        need(S(gx) == times(times(e, Sx), [list(r) for r in zip(*e)]), f'equivariance of S at point {p}')
print(f'SECOND CHECK PASSED: (2,2,1), {points} random integer points, exact arithmetic')
