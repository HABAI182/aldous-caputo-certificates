"""SECOND CHECKER (probabilistic, separate evaluation code) for REDUCED certificates of rcert.py (derived from verify_y2.py by mkverify2.py).  Pure Python integers/Fractions; flint only for characteristic polynomials.
 a rho: checked with verify2_core.rep_check (Coxeter relations, invariant positive form, full character).
 b Gram matrices: positive definite, from the strictly alternating signs of the characteristic polynomial of a rounded and shifted integer matrix.
 c at random integer points x with |x_i|<=10^6: the identities T, 2, 3 (theta_k |x|^2<x,L_k x>-tr(S L_k)=SOS_k) exactly, S1=0, tr(S L_4)<=|x|^2<x,L_4 x> directly, S(gx)=gS(x)g^T for ALL adjacent transpositions
   (first point only).  P_A x is computed by averaging the vector x over transpositions, not from projection matrices; S(x) is formed as a full matrix.
A false identity of degree 4 passes one point with probability <= 4/(2*10^6+1).     usage: verify_r2.py file.pkl [npoints] [seed] [corrupt]"""
import paths
import sys,pickle,math,random,time,itertools,hashlib
from fractions import Fraction as F
from flint import fmpz_mat
from verify2_core import rep_check
t0=time.time(); raw=open(sys.argv[1],'rb').read(); sha=hashlib.sha256(raw).hexdigest(); C=pickle.loads(raw); del raw; m=C['model']; la,h,hi,rho=tuple(m['la']),[F(v) for v in m['h']],m['hi'],m['rho']; n=sum(la); D=len(h); sizes=[2,3]; npt=int(sys.argv[2]) if len(sys.argv)>2 else 3; rnd=random.Random(int(sys.argv[3]) if len(sys.argv)>3 else 1)
gram=[(int(L),[[int(v) for v in r] for r in g]) for L,g in C['gram']]; th=dict(C['theta'])
if 'corrupt' in sys.argv: L,g=gram[0]; g=[[v*10**9 for v in r] for r in g]; g[0][0]+=g[0][0]//10**9; gram[0]=(L*10**9,g); print("control: one S Gram entry scaled by 1+1e-9")
print(f"file sha256 {sha}  mu={la}",flush=True); assert la[0]==4 and set(th)=={2,3} and 0<th[2]<=1 and 0<th[3]<=F(2,3) and {b[0] for b in m['blocks']}=={'S','T',2,3} and len(m['blocks'])==len(gram); assert all(F(a)/b==F(hi[0])/h[0]>0 for a,b in zip(hi,h)); assert rep_check(la,rho,h); print(f"a representation OK  t={time.time()-t0:.1f}s",flush=True)
for (ty,lab,pt,w,Qm),(L,g) in zip(m['blocks'],gram):
    r=len(g); assert L>0 and all(c>0 for c in w) and all(g[i][j]==g[j][i] for i in range(r) for j in range(i)); sc=max(g[i][i] for i in range(r)); assert sc>0; E=10**18
    cp=fmpz_mat([[g[i][j]*E//sc-(r+1 if i==j else 0) for j in range(r)] for i in range(r)]).charpoly().coeffs()      # floor error symmetric, entries in [0,1), norm <= r
    assert len(cp)==r+1 and all(int(c)*(-1)**(r-i)>0 for i,c in enumerate(cp)),f"block {ty} {lab} not positive definite"
print(f"b {len(gram)} Gram matrices positive definite OK  t={time.time()-t0:.1f}s",flush=True)
srho=[[[(j,F(v)) for j,v in enumerate(r) if v] for r in M] for M in rho]
def s_(j,x): return [sum(c*x[i] for i,c in r) for r in srho[j]]
def transp(i,j,x):
    """action of the transposition (i j), i<j"""
    for l in range(j-1,i,-1): x=s_(l,x)
    x=s_(i,x)
    for l in range(i+1,j): x=s_(l,x)
    return x
ip=lambda u,v: sum(a*b*c for a,b,c in zip(h,u,v))
def PA(A,x):
    """mean of x over Sym(A)"""
    for q in range(1,len(A)):
        y=list(x)
        for i in range(q): y=[a+b for a,b in zip(y,transp(A[i],A[q],x))]
        x=[a/(q+1) for a in y]
    return x
def ev(x,want):
    """x integers -> S(x) as Fractions, SOS values"""
    f1=[a*b for a,b in zip(hi,x)]; f={}
    for nu,(Ls,sel) in m['lev'][2].items():
        cols=[]
        for lam,nz,(T,a) in Ls:
            o=[[0]*T for _ in range(a)]
            for t,u,v,b,c in nz: o[b][t]+=c*f1[u]*f1[v]
            cols+=o
        f[nu]=[cols[i] for i in sel]      # copies x dim
    S=[[F(0)]*n for _ in range(n)]; sos={}
    for (ty,lab,pt,w,Qm),(L,g) in zip(m['blocks'],gram):
        if ty not in want: continue
        r=len(g); QT=[[int(v) for v in c] for c in Qm.T]; acc=F(0)
        def fin(raw):
            u=[sum(a*b for a,b in zip(c,raw)) for c in QT]; return u
        for t,c in enumerate(w):
            if ty=='S':
                U=[]
                for i in range(n):
                    raw_=[]
                    for nu,B in pt: Bt=[[int(v) for v in B[t,i,:,a]] for a in range(B.shape[3])]; raw_+=[sum(p*z for p,z in zip(cp_,ba) if z) for cp_ in f[nu] for ba in Bt]
                    U.append(fin(raw_))
                V=[[sum(a*b for a,b in zip(u,col)) for col in g] for u in U]
                for i in range(n):
                    for j in range(i,n): z=F(sum(a*b for a,b in zip(V[i],U[j])),L)/c; S[i][j]+=z; S[j][i]+=z if j>i else 0
            else:
                raw_=[]
                for nu,B in pt: Bt=[[int(v) for v in B[t,:,a]] for a in range(B.shape[2])]; raw_+=[sum(p*z for p,z in zip(cp_,ba) if z) for cp_ in f[nu] for ba in Bt]
                u=fin(raw_); acc+=F(sum(u[i]*sum(a*b for a,b in zip(g[i],u)) for i in range(r)))/c
        if ty!='S': sos.setdefault(ty,[]).append(acc/L)
    return S,sos
good=True
for it in range(npt):
    x=[rnd.randint(-10**6,10**6) for _ in range(D)]; S,o=ev(x,['S','T']+sizes); xf=[F(v) for v in x]; N=ip(x,x); tr=sum(S[i][i] for i in range(n)); res={'T':tr-N*N-sum(o['T'])}
    def two(k): A=tuple(range(k)); return N*ip(xf,[a-b for a,b in zip(xf,PA(A,xf))]),sum(S[i][i] for i in A)-sum(S[i][j] for i in A for j in A)/k
    for k in sizes: a,b=two(k); res[k]=th[k]*a-b-sum(o[k])
    a,b=two(4); res['4: inequality']=F(0) if b<=a else F(1); print(f"  size 4 at this point: tr(S L_4)/(|x|^2<x,L_4 x>) = {float(b/a):.4f}")
    ok=all(v==0 for v in res.values()) and all(sum(r)==0 for r in S)
    if it==0 and ok:
        for g in range(n-1):
            gx=s_(g,[F(v) for v in x]); l=math.lcm(*[v.denominator for v in gx]); S2,_=ev([int(v*l) for v in gx],['S']); z=list(range(n)); z[g],z[g+1]=g+1,g; ok&=all(S2[i][j]==S[z[i]][z[j]]*l**4 for i in range(n) for j in range(n))
    good&=ok; print(f"c point {it}{' (with equivariance of S)' if it==0 else ''}: {'OK' if ok else 'MISMATCH '+str([k for k,v in res.items() if v!=0])}  t={time.time()-t0:.1f}s",flush=True)
    if not good: break
print("VERDICT:","ACCEPTED (probabilistic second check)" if good else "REJECTED",sha)
