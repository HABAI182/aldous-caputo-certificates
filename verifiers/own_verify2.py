"""Referee's own check of a small certificate; shares no code with verify_det2.py.
All arithmetic in Python Fractions. The module matrices rho are taken from the file (NOT checked here). Gram PD by signs of the exact characteristic polynomial of a rigorously shifted rounding;
S(x), traces and slacks evaluated straight from the documented formula at random
rational-integer points; S(gx)=gS(x)g^-1; S1=0; and invariance of the slacks.
Identity test is random-point (probabilistic), so it complements rather than replaces step 4."""
import sys,pickle,random,math,time
from fractions import Fraction as F
import numpy as np
class Model: pass
t0=time.time();C=pickle.load(open(sys.argv[1],'rb'));s=C['model'];G=C['gram']
if isinstance(s,dict): m=Model();m.__dict__.update(s);s=m
la=s.la;d=s.d;h=[F(v) for v in s.h];hi=[int(v) for v in s.hi];n=sum(la);D=len(h);rho=s.rho
types=set();from flint import fmpz_mat
def gram(g):
    """(L, integer object matrix), refusing non-integral data"""
    if isinstance(g,tuple):
        L,A=int(g[0]),np.array(g[1],dtype=object); types.update(type(v).__name__ for v in A.ravel()); assert L>0 and all(type(v) is int for v in A.ravel()); return L,A
    types.update(type(v).__name__ for r in g for v in r); L=math.lcm(*[F(v).denominator for r in g for v in r]); return L,np.array([[int(F(v)*L) for v in r] for r in g],dtype=object)
for i in range(len(G)): G[i]=gram(G[i])
C=None
if 'mutate' in sys.argv: L,A=G[-1]; A=A*10**9; A[0,0]+=A[0,0]//10**9; G[-1]=(L*10**9,A); print('CONTROL: one Gram entry scaled by 1+1e-9')
def pd(LA):
    """rigorous: floor to 40 digits, subtract 2m*I (> rounding error), then all coefficients of the exact
    characteristic polynomial of a symmetric integer matrix must alternate strictly in sign"""
    A=LA[1]; m=len(A); mx=max(A[i,i] for i in range(m))
    if mx<=0 or not (A==A.T).all(): return False
    R=fmpz_mat(m,m,[int(A[i,j]*10**40//mx)-(2*m if i==j else 0) for i in range(m) for j in range(m)]); c=[int(v) for v in R.charpoly().coeffs()]
    return len(c)==m+1 and all(c[k]*(-1)**(m-k)>0 for k in range(m+1))
print(la,"degree",2*d,"blocks",len(G),"Gram entry types",types,"tags",sorted({str(b[0]) for b in s.blocks}),f"{time.time()-t0:.1f}s",flush=True)
allpd=all(pd(g) for g in G) and all(F(c)>0 for b in s.blocks for c in b[3])
print("all Gram positive definite (characteristic polynomial signs), weights positive:",allpd,f"{time.time()-t0:.1f}s",flush=True)
mv=lambda M,x:[sum(a*b for a,b in zip(r,x) if a) for r in M]
def feats(x):
    p=[a*b for a,b in zip(hi,x)];f={la:[[v] for v in p]}
    for e in range(2,d+1):
        g={}
        for nu,(Ls,sel) in s.lev[e].items():
            rows=None
            for lam,nz,(T,a) in Ls:
                q=len(f[lam][0]);o=[[0]*(a*q) for _ in range(T)]
                for t,u,v,b,c in nz:
                    for k in range(q): o[t][b*q+k]+=c*f[lam][u][k]*p[v]
                # verifier layout is (k,b) with k major
                o=[[r[b*q+k] for k in range(q) for b in range(a)] for r in o]
                rows=o if rows is None else [x_+y_ for x_,y_ in zip(rows,o)]
            g[nu]=rows if sel is None else [[r[int(i)] for i in sel] for r in rows]
        f=g
    return f
def ev(x):
    f=feats(x);S=[[F(0)]*n for _ in range(n)];sl={}
    for (ty,lab,pt,w,Q),g in zip(s.blocks,G):
        Lg,g=g;U=None
        for nu,B in pt:
            fn=np.array(f[nu],dtype=object)            # dim x mult
            Y=np.tensordot(B,fn,axes=([B.ndim-2],[0]))  # ...,m,mult
            Y=np.swapaxes(Y,-1,-2);Y=Y.reshape(Y.shape[:-2]+(-1,));U=Y if U is None else np.concatenate([U,Y],axis=-1)
        U=U.dot(np.array(Q,dtype=object));
        for t in range(len(w)):
            iw=1/(F(w[t])*Lg)
            if ty=='S':
                V=U[t].dot(g).dot(U[t].T)
                for i in range(n):
                    for j in range(n): S[i][j]+=iw*V[i,j]
            else: sl[ty]=sl.get(ty,F(0))+iw*U[t].dot(g).dot(U[t])
    return S,sl
nsq=lambda x:sum(a*b*b for a,b in zip(h,x))
def proj(k,x):
    # average over Sym(k) by successive coset sums
    for q in range(2,k+1):
        tot=list(x)
        for i in range(q-1):
            y=x
            for l in list(range(i,q-1))+list(range(q-3,i-1,-1)): y=mv(rho[l],y)
            tot=[a+b for a,b in zip(tot,y)]
        x=[F(a)/q for a in tot]
    return x
rng=random.Random(int(sys.argv[3]) if len(sys.argv)>3 else 777);ok=allpd
for trial in range(int(sys.argv[2])):
    x=[rng.randint(-10**6,10**6) for _ in range(D)];S,sl=ev(x);N=nsq(x)
    r={'T':sum(S[i][i] for i in range(n))-N**d-sl['T']}
    for k in range(2,la[0]+1):
        p=proj(k,x);E=N-sum(a*b*c for a,b,c in zip(h,p,x));tr=sum(S[i][i] for i in range(k))-sum(S[i][j] for i in range(k) for j in range(k))/k
        r[k]=N**(d-1)*E-tr-sl[k]
    rows=all(sum(q)==0 for q in S);j=trial%(n-1);S2,sl2=ev(mv(rho[j],x));P=list(range(n));P[j],P[j+1]=j+1,j
    eq=all(S2[a][b]==S[P[a]][P[b]] for a in range(n) for b in range(n))
    inv=all(sl2[t]==sl[t] for t in sl if t=='T' or j!=t-1)
    good=all(v==0 for v in r.values()) and rows and eq and inv;ok&=good
    print("point",trial,"residuals zero",all(v==0 for v in r.values()),"S1=0",rows,"equivariant",eq,"slack invariant",inv,f"{time.time()-t0:.1f}s",flush=True)
print("REFEREE CHECK",la,"PASS" if ok else "FAIL")
