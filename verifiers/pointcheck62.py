"""Second, differently structured check of cert (6,2): exact rational arithmetic at a few random and near-facial integer points, no use of equivariance,
invariant theory, slack Gram matrices or orbit representatives.  At every point x the vector y(x) in V and the full 8x8 matrix S(x) are computed and
  <y,L_A x> - tr(S L_A) >= 0  for ALL 238 sets A with 2<=|A|<=6,   tr S - <y,x> >= 0,   <y,x> > 0,   S1=0,   S >= 0 (exact LDL)
are tested.  This is a sanity check of the meaning of the certificate, not a proof.   usage: pointcheck62.py cert.json.gz [npoints]"""
import sys,gzip,json,math,itertools,time,numpy as np
from fractions import Fraction as F
t0=time.time(); J=json.load(gzip.open(sys.argv[1],'rt')); npt=int(sys.argv[2]) if len(sys.argv)>2 else 6; n=8; h=[F(v) for v in J['h']]; D=len(h); rho=[np.array([[F(v) for v in r] for r in M],dtype=object) for M in J['rho']]; hx=lambda s:int(s,16)
def dense(A): Z=np.zeros(math.prod(A['shape']),dtype=object); Z[A['ix']]=[hx(v) for v in A['v']]; return Z.reshape(A['shape'])
mon=J['monomials']; E={k:dense(v['E']) for k,v in J['covariants'].items()}; W={k:[F(c) for c in v['w']] for k,v in J['covariants'].items()}; C={k:(hx(v['den']),np.array([[hx(c) for c in r] for r in v['C']],dtype=object)) for k,v in J['multiplier'].items()}
Sb=[]
for b in J['blocks']:
    if b['tag']=='S':
        m=len(b['G']); G=np.zeros((m,m),dtype=object)
        for i,r in enumerate(b['G']):
            for j,v in enumerate(r): G[i,j]=G[j,i]=hx(v)
        Sb.append(([(p['nu'],dense(p['B'])) for p in b['parts']],[F(c) for c in b['w']],np.array([[hx(v) for v in r] for r in b['K']],dtype=object),hx(b['den']),G))
del J; I=np.array([[F(int(i==j)) for j in range(D)] for i in range(D)],dtype=object)
def ev(c): nz=np.nonzero(c)[0]; return {k:np.tensordot(c[nz],e[nz],axes=(0,0)) for k,e in E.items()}
PA={}
for k in range(2,7):          # P_[k] by averaging along cosets, then conjugation
    M=I
    for q in range(2,k+1):
        A=I.copy()
        for i in range(q-1):
            T=rho[q-2]
            for l in range(q-3,i-1,-1): T=rho[l].dot(T).dot(rho[l])
            A=A+T
        M=M.dot(A)/F(q)
    PA[tuple(range(k))]=M; todo=[tuple(range(k))]
    while todo:
        A=todo.pop()
        for j in range(n-1):
            B=tuple(sorted({j:j+1,j+1:j}.get(a,a) for a in A))
            if B not in PA: PA[B]=rho[j].dot(PA[A]).dot(rho[j]); todo.append(B)
assert len(PA)==238; print(f"[{time.time()-t0:5.1f}s] projections for {len(PA)} sets",flush=True); rng=np.random.default_rng(2027); keys=list(PA); worst={k:9. for k in range(2,7)}; wT=9.; bad=0
for z in range(npt):
    x=rng.integers(-4,5,D).astype(object)
    if z%2: A=keys[rng.integers(len(keys))]; v=PA[A].dot(x*20); L=math.lcm(*[F(a).denominator for a in v]); x=np.array([int(a*L) for a in v],dtype=object)*50+rng.integers(-1,2,D).astype(object)*(z%4==1)      # on or near a fixed space
    if not x.any(): x[0]=1
    c=np.array([x[a]*x[b]*x[d] for a,b,d in mon],dtype=object); f=ev(c); Y=[]
    for l in range(D):
        dc=np.array([sum(math.prod(int(x[t[s]]) for s in range(3) if s!=r) for r in range(3) if t[r]==l) for t in mon],dtype=object); g=ev(dc); Y.append(sum(sum(F(int(v))/w for v,w in zip((f[k].dot(Z)*g[k]).sum(axis=1),W[k]))/d for k,(d,Z) in C.items()))
    Y=np.array(Y,dtype=object); S=np.zeros((n,n),dtype=object)+F(0)
    for pt,w,K,d,G in Sb:
        U=np.concatenate([np.moveaxis(np.tensordot(f[k],B,axes=(0,2)),0,-2).reshape(B.shape[0],n,-1) for k,B in pt],axis=2)
        for t in range(len(w)): u=U[t].dot(K); S=S+u.dot(G).dot(u.T)*(F(1)/(w[t]*d))
    N=sum(a*b*b for a,b in zip(h,x)); yx=sum(Y*x); tr=sum(S[i,i] for i in range(n)); c1=not any(S.sum(axis=1)); c2=tr>=yx>0; R=S.copy(); psd=True; rank=0
    for k in range(n):          # exact LDL for a semidefinite matrix: a zero pivot is allowed only with a zero row
        if R[k,k]>0: rank+=1; R[k+1:,k+1:]=R[k+1:,k+1:]-np.outer(R[k+1:,k],R[k,k+1:])/R[k,k]
        elif R[k,k]<0 or any(R[k,k+1:]): psd=False; break
    ok=c1 and c2 and psd; nv=0
    wT=min(wT,float((tr-yx)/tr))
    for A,P in PA.items():
        s=sum(Y*(x-P.dot(x)))-(sum(S[i,i] for i in A)-sum(S[i,j] for i in A for j in A)/F(len(A))); ok&=s>=0; nv+=s<0; worst[len(A)]=min(worst[len(A)],float(s/tr))
    bad+=not ok; print(f"[{time.time()-t0:5.1f}s] point {z} {'near/on a fixed space' if z%2 else 'random'}: {'all conditions hold exactly' if ok else 'VIOLATION'} [S1=0 {c1}, tr S>=<y,x>>0 {c2}, S>=0 {psd} (rank {rank}), negative set slacks {nv} of {len(PA)}]",flush=True)
print("least (slack)/tr S by set size",{k:f"{v:.2e}" for k,v in worst.items()},f"trace slack {wT:.2e}; violations {bad}")
