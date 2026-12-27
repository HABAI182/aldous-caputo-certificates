#!/usr/bin/env python3
"""Exact verifier (Python standard library only).  Usage: python3 -I verify.py cert.json
Checks, over Q, every identity that the written proof uses.  No floating point, no randomness."""
import json,sys
from fractions import Fraction as Q
from itertools import permutations

if not __debug__: sys.exit('refusing to run: python -O disables the checks')
C=json.load(open(sys.argv[1]));mu=tuple(C['mu']);n=sum(mu);d=C['d'];eta=Q(C['eta'])
G=[[[Q(z) for z in r] for r in g] for g in C['gens']];h=[Q(z) for z in C['h']];D=len(h)
A=[[[Q(z) for z in r] for r in g] for g in C['gensA']];hA=[Q(z) for z in C['hA']];p=len(hA)
def mm(a,b): return [[sum(a[i][k]*b[k][j] for k in range(len(b)) if a[i][k]) for j in range(len(b[0]))] for i in range(len(a))]
I=lambda k:[[Q(int(i==j)) for j in range(k)] for i in range(k)]
def rep_ok(G,h):
    k=len(h);assert all(x>0 for x in h)
    for i,a in enumerate(G):
        assert mm(a,a)==I(k)
        assert all(h[r]*a[r][c]==h[c]*a[c][r] for r in range(k) for c in range(k))   # a is self-adjoint and orthogonal for diag(h)
        for j in range(i+1,len(G)):
            b=G[j]
            assert (mm(mm(a,b),a)==mm(mm(b,a),b)) if j==i+1 else (mm(a,b)==mm(b,a))
rep_ok(G,h);rep_ok(A,hA)
# characters: chi^mu via Frobenius formula, on every class
def partitions(n,m=None):
    m=m or n
    if n==0: yield ();return
    for k in range(min(n,m),0,-1):
        for r in partitions(n-k,k): yield (k,)+r
def chi(mu,cl):   # Murnaghan-Nakayama with beta numbers
    b=sorted(m+len(mu)-1-i for i,m in enumerate(mu))
    def f(b,cl):
        if not cl: return 1
        s=0;k=cl[0]
        for x in b:
            if x>=k and x-k not in b: s+=(-1)**sum(1 for y in b if x-k<y<x)*f(tuple(sorted([y for y in b if y!=x]+[x-k])),cl[1:])
        return s
    return f(tuple(b),cl)
def ch(G,k,cl):
    M=I(k);pos=0
    for l in cl:
        for i in range(pos,pos+l-1): M=mm(M,G[i])
        pos+=l
    return sum(M[i][i] for i in range(k))
for cl in partitions(n): assert ch(G,D,cl)==chi(mu,cl) and ch(A,p,cl)==chi((n-1,1),cl)
print('modules: OK  dim',D)
Mo=[tuple(m) for m in C['monos']];N=len(Mo)
def add(P,k,c):
    P[k]=P.get(k,0)+c
    if P[k]==0: del P[k]
def pmul(a,b):
    o={}
    for k,x in a.items():
        for l,y in b.items(): add(o,tuple(sorted(k+l)),x*y)
    return o
def padd(a,b,c=1):
    o=dict(a)
    for k,x in b.items(): add(o,k,c*x)
    return o
def subst(P,g): # P(g x)
    L=[{(j,):g[i][j] for j in range(D) if g[i][j]} for i in range(D)];cache={():{():Q(1)}}
    def m(t):
        if t not in cache: cache[t]=pmul(m(t[:-1]),L[t[-1]])
        return cache[t]
    o={}
    for k,x in P.items():
        for l,y in m(k).items(): add(o,l,x*y)
    return o
def comps(v,q):
    o=[{} for _ in range(q)]
    for k,c in v.items(): k=int(k);o[k//N][Mo[k%N]]=Q(c)
    return o
sq=C['squares'];assert all(Q(c)>0 for k in sq for c,_ in sq[k]);print('all weights of squares positive: OK',{k:len(v) for k,v in sq.items()})
S=[[{} for _ in range(p)] for _ in range(p)]
for c,v in sq['S']:
    v=comps(v,p)
    for a in range(p):
        for b in range(a,p): S[a][b]=padd(S[a][b],pmul(v[a],v[b]),Q(c))
for a in range(p):
    for b in range(a): S[a][b]=S[b][a]
def sos(L):
    o={}
    for c,v in L: f=comps(v,1)[0];o=padd(o,pmul(f,f),Q(c))
    return o
y=[{tuple(map(int,k.split(','))):Q(c) for k,c in P.items()} for P in C['y']]
X=[{(i,):Q(1)} for i in range(D)]
def ip(u,v):
    o={}
    for a in range(D): o=padd(o,pmul(u[a],v[a]),h[a])
    return o
r2=ip(X,X);rr={():Q(1)}
for _ in range(d): rr=pmul(rr,r2)
Yx=ip(y,X);trS={}
for a in range(p): trS=padd(trS,S[a][a],hA[a])
assert Yx==padd(sos(sq['P']),rr,eta) and eta>0;print('(1) <y,x> = eta|x|^%d + SOS: OK'%(2*d))
assert padd(trS,Yx,-2)==sos(sq['T']);print('(2) tr S - 2<y,x> = SOS: OK')
g=G[0];z=[padd(X[a],{(j,):g[a][j] for j in range(D) if g[a][j]},-1) for a in range(D)]
# 1-(12) on Vstd: tr(S L) = sum_{a,b} hA_a S_ab (1-s)_{ba}... with S=sum v v^T, <v,(1-s)v>=sum_{a,b} hA_a v_a (1-s)_{ab} v_b
tL={}
for a in range(p):
    for b in range(p):
        c=hA[a]*((1 if a==b else 0)-A[0][a][b])
        if c: tL=padd(tL,S[a][b],c)
assert padd(ip(y,z),tL,-1)==sos(sq['H']);print('(3) <y,(1-(12))x> - tr(S L_12) = SOS: OK')
for i,g in enumerate(G):
    gy=[subst(P,g) for P in y]
    for a in range(D):
        o={}
        for b in range(D):
            if g[a][b]: o=padd(o,y[b],g[a][b])
        assert o==gy[a]
    Sg={(a,b):subst(S[a][b],g) for a in range(p) for b in range(a,p)};q=A[i]
    for a in range(p):
        for b in range(a,p):
            o={}
            for k in range(p):
                for l in range(p):
                    c=q[a][k]*q[b][l]
                    if c: o=padd(o,S[k][l],c)
            assert o==Sg[a,b]
print('(4) y(gx)=g y(x), S(gx)=g S(x) g^T for all generators: OK');print('CERTIFICATE VALID')
