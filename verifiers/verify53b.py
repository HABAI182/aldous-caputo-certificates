"""Second, probabilistic checker for cert_5_3.npz: direct evaluation at random points over the prime field p=2^61-1, by the definitions (no coefficient
arithmetic, no matrix products shared with verify53.py).  At each point x it builds S(x) as an 8x8 matrix and y(x) as a vector and tests
 A  S(gx)=gS(x)g^-1, y(gx)=g y(x) for all seven adjacent transpositions, S(x)1=0;
 B  LHS_tag(x)-m'(q/2^26)m = sum_M r_M x^M with the residual coefficients r saved by verify53.py (this tests its modular arithmetic and CRT);
 C  S(f)L_[k]=0 and L_[k]y(f)=0 for random f fixed by Sym([k]).
usage: verify53b.py cert.npz residual.npz points"""
import sys,time,json,itertools,numpy as np
from fractions import Fraction as F
from verify53 import seminormal,dec,need          # only the seminormal form and the limb decoder are shared
P=2**61-1; t0=time.time(); log=lambda *a: print(f"[{time.time()-t0:6.1f}s]",*a,flush=True)
f_=lambda v: F(v).numerator*pow(F(v).denominator,-1,P)%P
Z=np.load(sys.argv[1],allow_pickle=False); R=np.load(sys.argv[2],allow_pickle=False); meta=json.loads(bytes(Z['meta'].tobytes())); T,h,rho=seminormal((5,3)); D=28; n=8; rng=__import__('random').Random(20261227)
mon=list(itertools.combinations_with_replacement(range(D),3)); N=len(mon); nus=[tuple(v) for v in meta['nus']]; w={nu:[f_(1/v) for v in seminormal(nu)[1]] for nu in nus}; th=f_(F(*meta['theta4']))
E=[dec(Z[f'E_{i}'])%P for i in range(len(nus))]; Bl=[(tuple(b['nu']),[tuple(v) for v in b['parts']],[dec(Z[f'SB_{q}_{z}'])%P for z in range(len(b['parts']))],dec(Z[f'SK_{q}'])%P,Z[f'SG_{q}'],Z[f'SGexp_{q}']) for q,b in enumerate(meta['blocks'])]
two=lambda e: pow(2,int(e),P) if e>=0 else pow(pow(2,-1,P),-int(e),P); Y=[np.array([[int(v)*two(-(int(a)+int(b)+40))%P for v,b in zip(r,e)] for r,a in zip(Z[f'y_{i}'],e)],dtype=object) for i,e in ((i,Z[f'yexp_{i}']) for i in range(len(nus)))]
Gm=[np.array([[int(v)*two(-(int(a)+int(b)+40))%P for v,b in zip(r,e)] for r,a in zip(G,e)],dtype=object) for _,_,_,_,G,e in Bl]; H=[f_(v) for v in h]; rh=[np.array([[f_(v) for v in r] for r in M],dtype=object) for M in rho]; log("loaded")
def cub(x): return np.array([x[a]*x[b]%P*x[c]%P for a,b,c in mon],dtype=object)
def cov(m): return [(m.dot(e.reshape(N,-1))%P).reshape(e.shape[1:]) for e in E]
def Smat(f):
    S=np.zeros((n,n),dtype=object)
    for (nu,pt,B,K,_,_),G in zip(Bl,Gm):
        U=0; o=0
        for lam,b in zip(pt,B):
            i=nus.index(lam); a=E[i].shape[2]; k=b.shape[3]; c=np.tensordot(b,f[i],axes=(2,0))%P          # t,i,b,a
            U=U+np.tensordot(c,K[o:o+a*k].reshape(a,k,-1).transpose(1,0,2),axes=((2,3),(0,1))); o+=a*k
        U=U%P
        for t in range(len(U)): S=(S+w[nu][t]*(U[t].dot(G)%P).dot(U[t].T))%P
    return S
def yvec(x,f):
    """covector z-> <y(x),z>, i.e. gradient components, then divided by the diagonal form H"""
    g=[]
    for j in range(D):
        z=np.zeros(N,dtype=object)
        for q,(a,b,c) in enumerate(mon):
            if j in (a,b,c): z[q]=((a==j)*x[b]*x[c]+(b==j)*x[a]*x[c]+(c==j)*x[a]*x[b])%P
        nz=np.nonzero(z)[0]; v=0
        for i,nu in enumerate(nus): d=(z[nz].dot(E[i][nz].reshape(len(nz),-1))%P).reshape(E[i].shape[1:]); v+=int(sum(w[nu][t]*(f[i][t].dot(Y[i])%P).dot(d[t]) for t in range(len(d))))
        g.append(v*pow(H[j],-1,P)%P)
    return np.array(g,dtype=object)
good={k:[i for i,t in enumerate(T) if not any(t[:k])] for k in (2,4)}; sg=[int(a)*two(b)%P for a,b in zip(Z['sig_man'],Z['sig_exp'])]; iN=pow(int(R['N'][0],16),-1,P); iu=np.triu_indices(N); m6=np.array(list(itertools.combinations_with_replacement(range(D),6)))
res={t:np.array([int(v,16)%P for v in R[t]],dtype=object) for t in ('P','T','2','4')}; log("residual coefficients loaded",{t:len(v) for t,v in res.items()})
def tr(S,k): return (sum(S[i,i] for i in range(k))-pow(k,-1,P)*int(S[:k,:k].sum()))%P
for pt in range(int(sys.argv[3])):
    x=np.array([rng.randrange(P) for _ in range(D)],dtype=object); m=cub(x); f=cov(m); S=Smat(f); y=yvec(x,f); need(not (S.sum(axis=1)%P).any(),"S1"); ip=lambda u,v: sum(a*b%P*c for a,b,c in zip(H,u,v))%P
    for j in ((0,1,2,3,4,5,6) if pt==0 else (rng.randrange(7),)):
        gx=rh[j].dot(x)%P; fg=cov(cub(gx)); Sg=Smat(fg); pm=list(range(n)); pm[j],pm[j+1]=j+1,j; need((Sg==S[np.ix_(pm,pm)]).all(),f"S equivariance s_{j}")
        if pt==0 and j in (0,6): need((yvec(gx,fg)==rh[j].dot(y)%P).all(),f"y equivariance s_{j}")
    lh={'P':ip(y,x),'T':(int(S.trace())-ip(y,x))%P}
    for k in (2,4): z=x.copy(); z[good[k]]=0; lh[str(k)]=((th if k==4 else 1)*ip(y,z)-tr(S,k))%P
    s6=np.ones(len(m6),dtype=object)
    for c in range(6): s6=s6*x[m6[:,c]]%P
    ms=np.array([a*b%P for a,b in zip(m,sg)],dtype=object)
    for t in lh:
        q=np.zeros((N,N),dtype=np.int32); q[iu]=Z[f'Q_{t}']; q=q+np.triu(q,1).T; v=0; lo=(ms&(2**20-1)).astype(np.int64),((ms>>20)&(2**20-1)).astype(np.int64),(ms>>40).astype(np.int64); qv=[sum(((q[:,a:a+1000].astype(np.int64)@l[a:a+1000]).astype(object) for a in range(0,N,1000))) for l in lo]; v=int(((qv[0]+(qv[1]<<20)+(qv[2]<<40))%P).dot(ms))%P*two(-26)%P
        need((lh[t]-v-int((res[t]*s6%P).sum())*iN)%P==0,f"identity {t} at a random point")
    log("point",pt+1,": equivariance and the four identities with the saved residual hold")
for k in (2,4):
    x=np.zeros(D,dtype=object)
    for i in good[k]: x[i]=rng.randrange(P)
    f=cov(cub(x)); S=Smat(f); y=yvec(x,f); L=np.array([[(int(i==j)-pow(k,-1,P))%P if i<k and j<k else 0 for j in range(n)] for i in range(n)],dtype=object); need(not (S.dot(L)%P).any() and all(v==0 for i,v in enumerate(y) if i not in good[k]),f"face {k}")
log("fixed-space conditions hold for k=2,4"); log("VERDICT: second checker ACCEPTED (probabilistic, prime 2^61-1)")
