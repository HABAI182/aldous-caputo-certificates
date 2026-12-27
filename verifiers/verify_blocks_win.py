#!/usr/bin/env python3
"""Exact checker for block certificates of  lambda_min(L(G),V_mu) >= constant * gap_RW(G).
Usage: python3 -I verify_blocks.py cert_321.json[.gz] [processes]
Exact integer/rational arithmetic only (Python int, fractions; FLINT integer matrices through python-flint).
No floating point, no randomness, no modular shortcut.  Does not import any code of the search."""
import sys,json,gzip,time
if not __debug__: sys.exit('refusing to run: python -O disables the checks')
from fractions import Fraction as Q
from itertools import combinations_with_replacement as cwr
from math import lcm,isqrt
from multiprocessing import get_context
from flint import fmpz_mat,fmpq_mat,fmpq
t0=time.time();fn=sys.argv[1];NP=int(sys.argv[2]) if len(sys.argv)>2 else 4
C=json.load(gzip.open(fn,'rt') if fn.endswith('.gz') else open(fn))
mu=tuple(C['mu']);n=sum(mu);const=Q(C['constant']);eta=Q(C['eta']);assert C['d']==3
G=[[[Q(z) for z in r] for r in g] for g in C['gens']];h=[Q(z) for z in C['h']];D=len(h)
A=[[[Q(z) for z in r] for r in g] for g in C['gensE']];hE=[Q(z) for z in C['hE']];pE=len(hE)
M3=[tuple(m) for m in C['monomials3']];M2=[tuple(m) for m in C['monomials2']]
assert sorted(M3)==sorted(cwr(range(D),3)) and sorted(M2)==sorted(cwr(range(D),2))
N,N2=len(M3),len(M2);I3={m:i for i,m in enumerate(M3)}
fq=lambda z:fmpq(z.numerator,z.denominator);qf=lambda z:Q(int(z.p),int(z.q))
def say(*a): print('[%4ds]'%(time.time()-t0),*a,flush=True)
# ---------- (0) the two modules
def mm(a,b): return [[sum((a[i][k]*b[k][j] for k in range(len(b)) if a[i][k] and b[k][j]),Q(0)) for j in range(len(b[0]))] for i in range(len(a))]
Id=lambda k:[[Q(int(i==j)) for j in range(k)] for i in range(k)]
def rep_ok(G,h):
    k=len(h);assert len(G)==n-1 and all(x>0 for x in h)
    for i,a in enumerate(G):
        assert mm(a,a)==Id(k) and all(h[r]*a[r][c]==h[c]*a[c][r] for r in range(k) for c in range(k))
        for j in range(i+1,len(G)):
            b=G[j];assert (mm(mm(a,b),a)==mm(mm(b,a),b)) if j==i+1 else (mm(a,b)==mm(b,a))
def partitions(n,m=None):
    m=m or n
    if n==0: yield ();return
    for k in range(min(n,m),0,-1):
        for r in partitions(n-k,k): yield (k,)+r
def chi(mu,cl):   # Murnaghan-Nakayama rule on beta numbers
    def f(b,cl):
        if not cl: return 1
        s=0;k=cl[0]
        for x in b:
            if x>=k and x-k not in b: s+=(-1)**sum(1 for y in b if x-k<y<x)*f(tuple(sorted([y for y in b if y!=x]+[x-k])),cl[1:])
        return s
    return f(tuple(sorted(m+len(mu)-1-i for i,m in enumerate(mu))),cl)
def ch(G,k,cl):
    M=Id(k);pos=0
    for l in cl:
        for i in range(pos,pos+l-1): M=mm(M,G[i])
        pos+=l
    return sum(M[i][i] for i in range(k))
# ---------- polynomials: a tuple of m polynomials is an m x (number of monomials) matrix over Q
def substitution(g,mons,d): # matrix R with (x^m)(g x) = sum_m' R[m,m'] x^m'
    ix={m:i for i,m in enumerate(mons)};lin=[[(l,g[k][l]) for l in range(D) if g[k][l]] for k in range(D)];R=[[0]*len(mons) for _ in mons]
    for i,m in enumerate(mons):
        acc={():Q(1)}
        for k in m:
            nw={}
            for t,c in acc.items():
                for l,v in lin[k]: u=tuple(sorted(t+(l,)));nw[u]=nw.get(u,0)+c*v
            acc=nw
        for t,c in acc.items(): R[i][ix[t]]=fq(c)
    return fmpq_mat([[z if z else fmpq(0) for z in r] for r in R])
def tableaux(lam): # sequences of rows
    if sum(lam)==0: return [()]
    o=[]
    for i in range(len(lam)):
        if lam[i]>(lam[i+1] if i+1<len(lam) else 0):
            l=list(lam);l[i]-=1
            while l and l[-1]==0: l.pop()
            o+=[t+(i,) for t in tableaux(tuple(l))]
    return o
def content(t): return [t[:p].count(t[p])-t[p] for p in range(len(t))]
def basis(B,p,NN): # {"den","v"} -> list over components of m x NN matrices
    a=[[[0]*NN for _ in B['v']] for _ in range(p)]
    for j,v in enumerate(B['v']):
        for k,z in v.items(): k=int(k);a[k//NN][j][k%NN]=int(z)
    f=fmpq(1,int(B['den']));return [fmpq_mat(fmpz_mat(x))*f for x in a]
zero=lambda B:all(z==0 for z in B.entries())
def action(i,comps,Ag,R): # (g V)(x) = Ag V(g x)
    W=[None if zero(c) else c*R[i] for c in comps];o=[]
    for a in range(len(comps)):
        t=fmpq_mat(comps[0].nrows(),comps[0].ncols())
        for b in range(len(comps)):
            c=Ag[i][a][b]
            if c and W[b] is not None: t=t+W[b]*fq(c)
        o.append(t)
    return o
def sqrtQ(z):
    a,b=isqrt(z.numerator),isqrt(z.denominator);assert a*a==z.numerator and b*b==z.denominator;return Q(a,b)
def family(lam,first,Ag,R,shift=0,check=False):
    """members f_T (T tableau of shape lam) generated from f_{T0} by f_{sT} = (s - 1/r) f_T, weights h_T.
    check=True: verifies exactly  s f_T = sum_T' M[T',T] f_T'  with one matrix M per generator, for all copies at once,
    and M diag(1/h) M^T = diag(1/h)."""
    Ts=tableaux(lam);f={Ts[0]:first};w={Ts[0]:Q(1)};todo=[Ts[0]];img={}
    for t in todo:
        c=content(t)
        for i in range(len(t)-1):
            r=c[i+1]-c[i]
            if abs(r)>1:
                u=list(t);u[i],u[i+1]=u[i+1],u[i];u=tuple(u)
                if u not in f or check: img[t,i]=action(shift+i,f[t],Ag,R)
                if u not in f: f[u]=[a-b*fmpq(1,r) for a,b in zip(img[t,i],f[t])];w[u]=w[t]*(1-Q(1,r*r));todo.append(u)
            elif check: img[t,i]=action(shift+i,f[t],Ag,R)
    assert len(f)==len(Ts) and all(x>0 for x in w.values())
    if check:
        ix={t:k for k,t in enumerate(Ts)}
        for i in range(sum(lam)-1):
            M=[[Q(0)]*len(Ts) for _ in Ts]
            for t in Ts:
                c=content(t);r=c[i+1]-c[i];rhs=[b*fmpq(1,r) for b in f[t]];M[ix[t]][ix[t]]=Q(1,r)
                if abs(r)>1:
                    u=list(t);u[i],u[i+1]=u[i+1],u[i];u=tuple(u);k=sqrtQ(w[t]*(1-Q(1,r*r))/w[u]);M[ix[u]][ix[t]]=k;rhs=[a+b*fq(k) for a,b in zip(rhs,f[u])]
                assert rhs==img[t,i],'covariance fails'
            for a in range(len(Ts)):
                for b in range(len(Ts)): assert sum(M[a][k]*M[b][k]/w[Ts[k]] for k in range(len(Ts)))==(1/w[Ts[a]] if a==b else 0)
    return [(w[t],f[t]) for t in Ts]
def intmat(B): a,b=B.numer_denom();return a,int(b)
def bilinear(terms,Cq): # sum over (weight w, matrices B1 (a x N), B2 (b x N)) of w * (cubic B1)^T Cq (cubic B2), as sextic form {monomial: Q}
    cz,cd=intmat(Cq);L=[];R=[];ws=[]
    for w,B1,B2 in terms:
        b1,d1=intmat(B1);b2,d2=intmat(B2);L.append(b1);R.append(cz*b2);ws.append(w/(d1*d2*cd))
    W=lcm(*[z.denominator for z in ws]);Lm=[];Rm=[]
    for b1,b2,w in zip(L,R,ws): Lm+=(b1*int(w*W)).table();Rm+=b2.table()
    P=(fmpz_mat(Lm).transpose()*fmpz_mat(Rm)).table();o={}
    for i,a in enumerate(M3):
        for j,z in enumerate(P[i]):
            if z: k=tuple(sorted(a+M3[j]));o[k]=o.get(k,0)+int(z)
    return {k:Q(z,W) for k,z in o.items() if z}
def addto(a,b,c=1):
    for k,z in b.items():
        s=a.get(k,0)+c*z
        if s: a[k]=s
        else: a.pop(k,None)
    return a
def gram(Gl): # symmetric matrix from its lower triangle; exact positive definiteness by LDL^T
    m=len(Gl);M=[[Q(Gl[max(i,j)][min(i,j)]) for j in range(m)] for i in range(m)];X=[r[:] for r in M]
    for k in range(m):
        d=X[k][k];assert d>0,'Gram matrix not positive definite'
        for i in range(k+1,m):
            f=X[k][i]/d
            if f:
                for j in range(i,m): X[i][j]-=f*X[k][j]
    return fmpq_mat([[fq(z) for z in r] for r in M])
def job(a):
    kind,idx=a;one=[[[Q(1)]]]*(n-1)
    if kind=='y':
        b=C['y'][idx];lam=tuple(b['shape']);assert sum(lam)==n
        Y=family(lam,basis(b['basisV2'],D,N2),G,R2,check=True);P=[c for c in C['blocks'] if c['kind']=='P' and tuple(c['shape'])==lam];assert len(P)==1
        F=family(lam,basis(P[0]['basis'],1,N),one,R3,check=True);cf=fmpq_mat([[fq(Q(z)) for z in r] for r in b['coef']]);res=[]
        for Z in (Id(D),[[Id(D)[i][j]-G[0][i][j] for j in range(D)] for i in range(D)]):  # <y(x),x>  and <y(x),(1-(12))x>
            terms=[]
            for (w,V),(w2,f) in zip(Y,F):
                assert w==w2;u=[[0]*N for _ in range(V[0].nrows())];U=fmpq_mat(V[0].nrows(),N)
                for k in range(D):
                    t=fmpq_mat(V[0].nrows(),N2);nz=False
                    for p in range(D):
                        if Z[p][k]: t=t+V[p]*fq(h[p]*Z[p][k]);nz=True
                    if nz: U=U+t*TIMES[k]
                terms.append((1/w,U,f[0]))
            res.append(bilinear(terms,cf))
        return kind,b['shape'],res
    b=C['blocks'][idx];lam=tuple(b['shape']);k=b['kind'];Gm=gram(b['gram_lower']);assert Gm.nrows()==len(b['basis']['v'])
    if k=='S':
        assert sum(lam)==n;f=family(lam,basis(b['basis'],pE,N),A,R3,check=True)
        tr=bilinear([(hE[a]/w,V[a],V[a]) for w,V in f for a in range(pE) if not zero(V[a])],Gm)
        T=[]                                                 # <v,(1-s)v> = |(1-s)v|^2/2 for the reflection s=(12)
        for w,V in f:
            for a in range(pE):
                t=V[a]
                for c in range(pE):
                    if A[0][a][c]: t=t-V[c]*fq(A[0][a][c])
                if not zero(t): T.append((hE[a]/w/2,t,t))
        return k,b['shape'],[tr,bilinear(T,Gm) if T else {}]
    if k=='H': assert sum(lam)==n-2;f=family(lam,basis(b['basis'],1,N),one,R3,shift=2)
    else: assert k in 'TP' and sum(lam)==n;f=family(lam,basis(b['basis'],1,N),one,R3)
    return k,b['shape'],[bilinear([(1/w,V[0],V[0]) for w,V in f],Gm)]
if __name__=='__main__':
    assert eta>0 and const>0;rep_ok(G,h);rep_ok(A,hE)
    for cl in partitions(n): assert ch(G,D,cl)==chi(mu,cl) and ch(A,pE,cl)==chi((n-1,1),cl)
    say('(0) modules V_%s (dim %d) and V_(%d,1): Coxeter relations, invariant forms, characters: OK'%(mu,D,n-1))
R3=[substitution(g,M3,3) for g in G];R2=[substitution(g,M2,2) for g in G]
TIMES=[]                                                      # multiplication by x_k: quadratic -> cubic monomials
for k in range(D):
    t=[[0]*N for _ in M2]
    for i,m in enumerate(M2): t[i][I3[tuple(sorted(m+(k,)))]]=1
    TIMES.append(fmpq_mat(fmpz_mat(t)))
if __name__=='__main__':
    jobs=[('b',i) for i in range(len(C['blocks']))]+[('y',i) for i in range(len(C['y']))]
    jobs.sort(key=lambda j:-(len(C['blocks'][j[1]]['basis']['v'])*(5 if C['blocks'][j[1]]['kind']=='S' else 1) if j[0]=='b' else 1000))
    tot={k:{} for k in ('trS','S12','T','H','P','yx','yz')};cnt={}
    with get_context('spawn').Pool(NP) as pool:
        for k,sh,res in pool.imap_unordered(job,jobs,chunksize=1):
            keys={'S':('trS','S12'),'y':('yx','yz')}.get(k,(k,));cnt[k]=cnt.get(k,0)+1
            for q,z in zip(keys,res): addto(tot[q],z)
    say('Gram matrices exactly positive definite, blocks:',{k:v for k,v in cnt.items() if k!='y'})
    say('(4) covariance y(gx)=g y(x), S(gx)=g S(x) g^T for every adjacent transposition: OK')
    r2={(p,p):h[p] for p in range(D)};r6={():Q(1)}
    for _ in range(3):
        o={}
        for a,x in r6.items():
            for b,z in r2.items(): t=tuple(sorted(a+b));o[t]=o.get(t,0)+x*z
        r6=o
    d1=dict(tot['yx']);addto(d1,tot['P'],-1);addto(d1,r6,-eta);assert d1=={},'identity (1)';say('(1) <y,x> = eta|x|^6 + SOS: OK, eta =',eta)
    d2=dict(tot['trS']);addto(d2,tot['yx'],-const);addto(d2,tot['T'],-1);assert d2=={},'identity (2)';say('(2) tr S - %s<y,x> = SOS: OK'%const)
    d3=dict(tot['yz']);addto(d3,tot['S12'],-1);addto(d3,tot['H'],-1);assert d3=={},'identity (3)';say('(3) <y,(1-(12))x> - tr(S(1-(12))) = SOS: OK')
    say('monomials of degree 6 compared:',len(tot['yx']),len(tot['trS']),len(tot['yz']));print('CERTIFICATE VALID: lambda_min(L(G),V_%s) >= %s gap_RW(G)'%(mu,const))

