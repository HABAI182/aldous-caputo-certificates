"""EXACT verifier for the reduced degree-6 certificate with a free quintic multiplier, shape (5,3), n=8.  Needs numpy, scipy.sparse, python-flint only;
imports nothing from the generator.  usage: verify53.py cert.npz [struct] [ident] [tags=P,T,2,4] [corrupt=...]      (default: struct and ident, all tags)
CLAIM CHECKED.  V=V_(5,3), S: V->Sym(R^8) of degree 6, y: V->V of degree 5, both S_8-equivariant, S>=0, S1=0, theta=3/4, and with m(x)=all cubic monomials
  (P) <y,x>=m'Q_P m   (T) tr S-<y,x>=m'Q_T m   (2) <y,L_[2]x>-tr(S L_[2])=m'Q_2 m   (4) theta<y,L_[4]x>-tr(S L_[4])=m'Q_4 m
with Q_P positive definite and Q_T,Q_2,Q_4 positive semidefinite.
STRUCT 1 rho=Young seminormal form: Coxeter relations, invariance of H, character = Murnaghan-Nakayama; L_[k] is a coordinate projection.
       2 the size reduction 3<-2, 5<-4 (exact).   3 covariants and branching tensors intertwine; S1=0.   4 Gram matrices of S positive definite.
IDENT  5 N*(LHS-m'(q/2^26)m) has integer coefficients; they are computed modulo primes p<2^20 (float64 dgemm on symmetric residues, all partial sums < 2^53,
       hence exact) and recovered by CRT, using an a-priori bound.  Coefficients of degree <=1 in the coordinates moved by L_[k] must vanish exactly.
       6 The remaining (tiny) residual r is written as m'G(r)m by bigraded polarisation.  With an integer matrix L:  q/2^26-LL'/2^56 is shown to be
       diagonally dominant with a surplus exceeding every absolute row sum of G(r).  So Q=LL'/2^56+(q/2^26-LL'/2^56)+G(r) is positive (semi)definite."""
import os
os.environ['OPENBLAS_NUM_THREADS']=os.environ.get('VT','12')
import sys,time,math,json,itertools,hashlib,numpy as np,scipy.sparse as sp
from fractions import Fraction as F
from concurrent.futures import ThreadPoolExecutor
from flint import fmpq_mat,fmpq,fmpz_mat
t0=time.time(); log=lambda *a: print(f"[{time.time()-t0:6.1f}s]",*a,flush=True)
def need(c,msg):
    if not c: log("REJECTED:",msg); os._exit(1)
def need_k(bd,pr):
    """number of primes whose product exceeds bd"""
    k=1
    while math.prod(pr[:k])<=bd: k+=1
    return k
def isprime(q): return q>2 and q%2==1 and all(q%r for r in range(3,math.isqrt(q)+1,2))
def primes(top,k):
    o=[]; q=top-1
    while len(o)<k:
        if isprime(q): o.append(q)
        q-=2 if q%2 else 1
    return o
def dec(L):
    A=np.zeros(L.shape[1:],dtype=object)
    for l in range(len(L)-1,-1,-1): A=A*(1<<30)+L[l].astype(np.int64).astype(object)
    return A
def lmod(L,p):
    """limb array mod p, int64 residues in [0,p)"""
    r=np.zeros(L.shape[1:],dtype=np.int64)
    for l in range(len(L)): r+=(L[l].astype(np.int64)%p)*pow(2,30*l,p)%p
    return r%p
def lfloat(L): return sum(np.abs(L[l]).astype(float)*2.**(30*l) for l in range(len(L)))          # upper bound of |A|
# ---------- Young's seminormal form, tableaux as row words
def syts(la):
    if sum(la)==0: return [()]
    o=[]
    for i in range(len(la)):
        if i==len(la)-1 or la[i]>la[i+1]: mu=list(la); mu[i]-=1; o+=[t+(i,) for t in syts(tuple(mu))]
    return o
def content(t,j): return t[:j].count(t[j])-t[j]
def seminormal(la):
    """order: breadth used by the file (depth first from the first tableau of syts); M[j] rational matrices, norms c with M^T diag(c) M=diag(c)"""
    n=sum(la); T0=syts(tuple(la))[0]; c={T0:F(1)}; todo=[T0]
    while todo:
        t=todo.pop()
        for j in range(n-1):
            a=content(t,j+1)-content(t,j)
            if abs(a)>1:
                u=t[:j]+(t[j+1],t[j])+t[j+2:]
                if u not in c: c[u]=c[t]*(1-F(1,a*a)); todo.append(u)
    T=list(c); ix={t:i for i,t in enumerate(T)}; w=[c[t] for t in T]; R=[]
    for j in range(n-1):
        M=[[F(0)]*len(T) for _ in T]
        for t,i in ix.items():
            a=content(t,j+1)-content(t,j); M[i][i]=F(1,a)
            if abs(a)>1:
                u=ix[t[:j]+(t[j+1],t[j])+t[j+2:]]; z=(1-F(1,a*a))*w[i]/w[u]; r=F(math.isqrt(z.numerator),math.isqrt(z.denominator)); need(r*r==z,"irrational entry"); M[u][i]=r
        R.append(M)
    return T,w,R
def MN(la,ct):
    if not ct: return 1
    r=ct[0]; L=len(la); b=[la[i]+L-1-i for i in range(L)]; s=0
    for i in range(L):
        x=b[i]-r
        if x>=0 and x not in b: nb=sorted([x if y==b[i] else y for y in b],reverse=True); s+=(-1)**sum(1 for y in b if x<y<b[i])*MN(tuple(nb[k]-(L-1-k) for k in range(L)),ct[1:])
    return s
def parts(n,m=None):
    m=n if m is None else m
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
q_=lambda M: fmpq_mat([[fmpq(v.numerator,v.denominator) for v in map(F,r)] for r in M])
def eye(n): return q_([[int(i==j) for j in range(n)] for i in range(n)])
class Cert:
    def __init__(s,fn,corrupt):
        s.sha=hashlib.sha256(open(fn,'rb').read()).hexdigest(); log("SHA-256",s.sha); s.Z=np.load(fn,allow_pickle=False); s.meta=json.loads(bytes(s.Z['meta'].tobytes())); s.A={k:s.Z[k] for k in s.Z.files if k[0]!='Q'}; s.la=tuple(s.meta['la']); need(s.la==(5,3),"shape"); s.n=8; s.nus=[tuple(v) for v in s.meta['nus']]; s.T,s.h,s.rho=seminormal(s.la); s.D=len(s.T); s.th=F(*s.meta['theta4']); s.good={k:[i for i,t in enumerate(s.T) if not any(t[:k])] for k in (2,4)}
        s.sn={nu:seminormal(nu) for nu in s.nus}; s.mon=list(itertools.combinations_with_replacement(range(s.D),3)); s.mi=np.array(s.mon); s.ix={m:i for i,m in enumerate(s.mon)}; s.N=len(s.mon); s.E=[s.A[f'E_{i}'] for i in range(len(s.nus))]
        if corrupt=='E': z=tuple(v[0] for v in np.nonzero(s.E[4][0])); s.E[4][0][z]+=1; log("CONTROL: covariant entry changed by 1")
        if corrupt=='B': z=tuple(v[5] for v in np.nonzero(s.A['SB_2_0'][0])); s.A['SB_2_0'][0][z]+=1; log("CONTROL: branching entry changed by 1")
        if corrupt=='K': z=tuple(v[0] for v in np.nonzero(s.A['SK_2'][0])); s.A['SK_2'][0][z]+=1; log("CONTROL: entry of K changed by 1")
        if corrupt=='G': s.A['SG_2'][0,0]+=int(s.A['SG_2'][0,0])//20; log("CONTROL: one diagonal entry of a Gram matrix of S multiplied by 1.05")
        if corrupt=='Gneg': s.A['SG_2'][0,0]=-1; log("CONTROL: negative diagonal entry in a Gram matrix of S")
        if corrupt=='y': s.A['y_4'][0,0]+=int(s.A['y_4'][0,0])//20; log("CONTROL: one multiplier coefficient multiplied by 1.05")
        if corrupt=='theta': s.th=F(7,10); log("CONTROL: theta=7/10 instead of 3/4")
        for i,nu in enumerate(s.nus): need(s.E[i].shape[1:3]==(s.N,len(s.sn[nu][0])),"tensor shape")
        s.bl=[]
        for b,B in enumerate(s.meta['blocks']):
            pt=[tuple(v) for v in B['parts']]; need(len(set(pt))==len(pt) and all(v in s.nus for v in pt),"parts"); s.bl.append((tuple(B['nu']),pt,[s.A[f'SB_{b}_{z}'] for z in range(len(pt))],s.A[f'SK_{b}'],s.A[f'SG_{b}'],s.A[f'SGexp_{b}']))
def struct(s):
    n,D=s.n,s.D; R=[q_(M) for M in s.rho]; I=eye(D); H=q_([[s.h[i] if i==j else 0 for j in range(D)] for i in range(D)])
    need(all(R[j]*R[j]==I for j in range(7)) and all(R[j]*R[j+1]*R[j]==R[j+1]*R[j]*R[j+1] for j in range(6)) and all(R[i]*R[j]==R[j]*R[i] for i in range(7) for j in range(i+2,7)),"Coxeter relations"); need(all(M.transpose()*H*M==H for M in R) and min(s.h)>0,"invariance of H")
    for ct in parts(n):
        M=I; o=0
        for c in ct:
            for j in range(o,o+c-1): M=M*R[j]
            o+=c
        need(sum((M[i,i] for i in range(D)),fmpq(0))==MN(s.la,ct),"character")
    log("1 module V_(5,3), dimension",D,": Coxeter relations, invariant form and all 22 character values")
    P={}
    for k in (2,3,4,5):
        g=[i for i,t in enumerate(s.T) if not any(t[:k])]; St=[]
        for j in range(k-1):
            for r in range(D): St.append([R[j][r,c]-(1 if r==c else 0) for c in range(D)])
        need(D-fmpq_mat(St).rank()==len(g) and all(R[j][r,c]==(1 if r==c else 0) for j in range(k-1) for c in g for r in range(D)),"fixed space"); Pk=q_([[int(i==j and i in g) for j in range(D)] for i in range(D)]); P[tuple(range(k))]=Pk; todo=[tuple(range(k))]
        while todo:
            A=todo.pop()
            for j in range(4):
                if (j in A)!=(j+1 in A):
                    B=tuple(sorted((set(A)-{j,j+1})|({j,j+1}-set(A))))
                    if B not in P: P[B]=R[j]*P[A]*R[j]; todo.append(B)
    L=lambda A: I-P[A]; Lr=lambda A: q_([[F(int(i==j and i in A))-(F(1,len(A)) if i in A and j in A else 0) for j in range(n)] for i in range(n)]); C=itertools.combinations; ssum=lambda it: (lambda l: sum(l[1:],l[0]))(list(it))
    need(Lr(range(3))==ssum(Lr(B) for B in C(range(3),2))*fmpq(2,3) and Lr(range(5))==ssum(Lr(B) for B in C(range(5),4))*fmpq(4,15),"R^8 identities"); need(L((0,1,2))==ssum(L(B) for B in C(range(3),2))*fmpq(2,3),"size 3 on V")
    M=L(tuple(range(5)))-ssum(L(B) for B in C(range(5),4))*(fmpq(4,15)*fmpq(s.th.numerator,s.th.denominator)); need(all(M[i,j]==0 for i in range(D) for j in range(D) if i!=j) and all(M[i,i]>=0 for i in range(D)),"size 5 on V"); need(s.th<=1,"theta<=1")
    log("2 L_[3]=(2/3)sum L_pair on R^8 and V;  L_[5]=(4/15)sum L_B on R^8 and L_[5]>=(4/15)theta sum L_B on V, theta =",s.th)
    pr=primes(2**27,9); PP=math.prod(pr); ex=ThreadPoolExecutor(8); cnt=0; sm={}
    def mat(M,p):       # transposed seminormal matrix: f_s(gx)=sum_s' R[s,s'] f_s'(x), R=M^T
        return np.array([[v.numerator*pow(v.denominator,-1,p)%p for v in r] for r in M],dtype=np.int64).T
    for nu,(T,w,Rn) in s.sn.items():
        need(min(w)>0,"weights")
        for M in Rn: A=q_(M); W=q_([[w[i] if i==j else 0 for j in range(len(w))] for i in range(len(w))]); need(A.transpose()*W*A==W and A*A==eye(len(w)),"weights invariant")
    den=lambda M: math.lcm(*[v.denominator for r in M for v in r]); mxa=lambda M: max(max(sum(abs(v) for v in r) for r in M),max(sum(abs(v) for v in r) for r in zip(*M)))
    Emax=max(float(lfloat(E).max()) for E in s.E); worst=0.
    for j in range(7):
        row=[[(c,v) for c,v in enumerate(r) if v] for r in s.rho[j]]; tr=[]
        for z,(a,b,c) in enumerate(s.mon):
            for x,u in row[a]:
                for y,v in row[b]:
                    for t,w in row[c]: tr.append((s.ix[tuple(sorted((x,y,t)))],z,u*v*w))
        r_=np.array([t[0] for t in tr]); c_=np.array([t[1] for t in tr]); dP=den(s.rho[j])**3
        for i,nu in enumerate(s.nus): bd=2*Emax*(8*max(1.,float(mxa(s.rho[j])))**3*30+float(mxa(s.sn[nu][2][j])))*dP*den(s.sn[nu][2][j]); worst=max(worst,bd)
        def go(p):
            Pm=sp.csr_matrix((np.array([v.numerator%p*pow(v.denominator,-1,p)%p for _,_,v in tr],dtype=np.int64),(r_,c_)),shape=(s.N,s.N)); Pm.data%=p; ok=True      # (P^T E): coefficient of x^m' in f(gx)
            for i,nu in enumerate(s.nus):
                Em=lmod(s.E[i],p); N,d,a=Em.shape; Rm=sp.csr_matrix(mat(s.sn[nu][2][j],p)); lhs=(Pm@Em.reshape(N,-1))%p; rhs=(Rm@Em.transpose(1,0,2).reshape(d,-1))%p; ok&=bool((lhs.reshape(N,d,a).transpose(1,0,2).reshape(d,-1)==rhs).all())
            return ok
        need(all(ThreadPoolExecutor(9).map(go,pr)),f"covariants under s_{j}"); cnt+=len(s.nus)
    need(worst*2<PP,"modulus too small"); log("3a covariants intertwine:",cnt,"identities, integer bound 2^%.0f, modulus 2^%.0f"%(math.log2(worst),math.log2(PP))); cnt=0
    for b,(nu,pt,Bs,K,G,ge) in enumerate(s.bl):
        for lam,B in zip(pt,Bs):
            need(not (sum(B[l].astype(np.int64).astype(object).sum(axis=1)*(1<<(30*l)) for l in range(len(B)))!=0).any(),"S1=0"); need(B.shape[1:4]==(len(s.sn[nu][0]),n,len(s.sn[lam][0])),"B shape"); bm=float(lfloat(B).max())
            for j in range(7):
                pm=list(range(n)); pm[j],pm[j+1]=j+1,j; Ml,Mn=s.sn[lam][2][j],s.sn[nu][2][j]; need(2*bm*float(mxa(Ml)+mxa(Mn))*den(Ml)*den(Mn)*2<PP,"modulus")
                for p in pr[:need_k(2*bm*float(mxa(Ml)+mxa(Mn))*den(Ml)*den(Mn)*2,pr)]:
                    Bm=lmod(B,p); t,_,d,k=Bm.shape; x=(sp.csr_matrix(mat(Ml,p)).T@Bm.transpose(2,0,1,3).reshape(d,-1))%p; y=(sp.csr_matrix(mat(Mn,p))@Bm[:,pm].reshape(t,-1))%p
                    need((x.reshape(d,t,n,k).transpose(1,2,0,3)==y.reshape(t,n,d,k)).all(),"S tensor intertwining")
                cnt+=1
    log("3b tensors of S intertwine:",cnt,"identities; S(x)1=0")
    for b,(nu,pt,Bs,K,G,ge) in enumerate(s.bl):
        need((G==G.T).all() and G.shape[0]==K.shape[2] and all(fmpz_mat([[int(v) for v in r[:k]] for r in G[:k]]).det()>0 for k in range(1,len(G)+1)),"Gram matrix of S not positive definite")
    log("4 all",len(s.bl),"Gram matrices of S are symmetric and positive definite, largest",max(len(b[4]) for b in s.bl),"; peak %.2f"%peak())
def ident(s,tags,save=None):
    N,D,n=s.N,s.D,s.n; mi=s.mi; ex=ThreadPoolExecutor(12); ch=[slice(a,min(a+300,N)) for a in range(0,N,300)]
    # product table of monomials
    key=lambda m: ((((m[...,0]*D+m[...,1])*D+m[...,2])*D+m[...,3])*D+m[...,4])*D+m[...,5]; m6=np.array(list(itertools.combinations_with_replacement(range(D),6)),dtype=np.int64); k6=key(m6); need((np.diff(k6)>0).all(),"order"); idx=np.zeros((N,N),dtype=np.int32)
    def go(c): x=np.concatenate([np.broadcast_to(mi[c][:,None],(c.stop-c.start,N,3)),np.broadcast_to(mi[None],(c.stop-c.start,N,3))],axis=2); x=np.sort(x,axis=2); idx[c]=np.searchsorted(k6,key(x))
    list(ThreadPoolExecutor(4).map(go,ch)); M6=len(m6); log("5 monomials of degree 6:",M6,"; peak %.2f"%peak())
    off={}; o=0
    for nu,E in zip(s.nus,s.E): off[nu]=o; o+=E.shape[2]*E.shape[3]
    need(o==N,"covariants do not fill Sym^3"); seg=[(off[nu]+t*E.shape[3],off[nu]+(t+1)*E.shape[3]) for nu,E in zip(s.nus,s.E) for t in range(E.shape[2])]; iw={nu:[1/w for w in s.sn[nu][1]] for nu in s.nus}; W=math.lcm(*[v.denominator for nu in s.nus for v in iw[nu]]); ye=[s.A[f'yexp_{i}'] for i in range(len(s.nus))]; sm,se=s.A['sig_man'],s.A['sig_exp']; need((sm>0).all(),"sigma")
    mxe=max([0]+[int(2*v.max()+40) for v in ye]+[int(2*b[5].max()+40) for b in s.bl]+[int(26-2*se.min())]); Nt=W*4*s.th.denominator<<mxe      # common denominator of all coefficients
    def blocks(mod,scal,absd):
        """nonzero blocks of the middle matrices.  mod: limb array -> matrix, scal: Fraction -> scalar"""
        Zy=np.zeros((N,N))
        for i,nu in enumerate(s.nus):
            a=len(ye[i]); d=len(iw[nu]); y=s.A[f'y_{i}']; e=ye[i]; Y=np.array([[scal(F(int(y[p,q]))/F(2)**int(e[p]+e[q]+40)) for q in range(a)] for p in range(a)],dtype=float)
            for t in range(d): z=off[nu]+t*a; v=Y*scal(iw[nu][t]); Zy[z:z+a,z:z+a]=v if absd else np.fmod(v,PR[0])
        return Zy
    PR=[0]
    def red(A):
        p=PR[0]
        if A.ndim==2 and A.shape[0]>600: list(ex.map(lambda c: A.__setitem__(c,A[c]-p*np.rint(A[c]/p)),[slice(a,min(a+300,len(A))) for a in range(0,len(A),300)])); return A
        return A-p*np.rint(A/p)
    def middle(mod,scal,absd,tag):
        """X with tr S (tag T) or tr(S L_[k]) = m'(C X C')m"""
        X=np.zeros((N,N)); rd=(lambda A:A) if absd else red
        for nu,pt,Bs,K,G,ge in s.bl:
            Km=mod(K).astype(float); q=G.shape[0]; Gm=np.array([[scal(F(int(G[i,j]))/F(2)**int(ge[i]+ge[j]+40)) for j in range(q)] for i in range(q)],dtype=float); iwm=np.array([scal(v) for v in iw[nu]],dtype=float); pos=[]; Y=[]; o=0
            for lam,B in zip(pt,Bs):
                Bm=mod(B).astype(float); t,_,d,k=Bm.shape; a=s.E[s.nus.index(lam)].shape[3]; Kp=Km[o:o+a*k].reshape(a,k,q); o+=a*k; V=rd(np.einsum('tisb,abq->saqti',Bm,Kp,optimize=True)); Y.append(V.reshape(d*a,q,t,n)); pos.append(np.arange(off[lam],off[lam]+d*a))
            need(o==len(Km),"K shape"); Y=np.concatenate(Y); pos=np.concatenate(pos); cf=[1.]*n
            if tag!='T': Y=np.concatenate([Y[:,:,:,:tag],rd(Y[:,:,:,:tag].sum(3))[:,:,:,None]],axis=3); cf=[1.]*tag+[scal(F(-1,tag)) if not absd else 1./tag]
            Yw=rd(rd(np.einsum('rqti,t->rqti',Y,iwm))*np.array(cf)); R=len(Y); YG=rd(np.einsum('rqti,qv->rvti',Yw,Gm,optimize=True)); Q=rd(YG.reshape(R,-1)@Y.reshape(R,-1).T); X[np.ix_(pos,pos)]+=Q
        return rd(X)
    wm={'P':np.full(N,3.),'T':np.full(N,3.)}
    for k in (2,4): v=np.ones(D); v[s.good[k]]=0; wm[k]=v[mi].sum(1)
    tq={}
    for t in tags: A=np.zeros((N,N),dtype=np.int32); iu=np.triu_indices(N); A[iu]=s.Z[f'Q_{t}']; tq[t]=A
    def poly(R): return sum(ex.map(lambda c: np.bincount(idx[c].ravel(),weights=R[c].ravel(),minlength=M6),ch))
    def lhs(C,Zy,mid,scal,absd):
        """yields tag, matrix R with LHS=m'Rm"""
        rd=(lambda A:A) if absd else red; CZ=np.empty_like(C); list(ex.map(lambda z: CZ.__setitem__((slice(None),slice(*z)),C[:,z[0]:z[1]]@Zy[z[0]:z[1],z[0]:z[1]]),seg)); Ay=rd(rd(CZ)@C.T); del CZ
        for t in tags:
            R=Ay*(wm[t]*(1. if t!='T' or absd else -1.))[None]
            if t==4: R=rd(rd(R)*scal(s.th))
            if t!='P': X=mid(t); B=rd(rd(C@X)@C.T); R=R+(B if absd or t=='T' else -B)
            yield t,R
    CL=[E.transpose(0,1,2,3).reshape(len(E),N,-1) for E in s.E]
    # a-priori bound with absolute values
    af=lambda x: abs(float(x)); C=np.concatenate([lfloat(E) for E in CL],axis=1); sg=sm*2.**se.astype(float); bound={t:(float(poly(R).max())+float(poly(np.abs(tq[t]+np.triu(tq[t],1).T)*sg[:,None]*sg[None]/2**26).max()))*1.01 for t,R in lhs(C,blocks(lfloat,af,True),lambda t: middle(lfloat,af,True,t),af,True)}; bits=max(math.log2(v) for v in bound.values())+math.log2(Nt)+3; pr=primes(2**20,int(bits/19.99)+2); need(math.log2(math.prod(pr))>bits,"primes"); need(all(Nt%p for p in pr),"prime divides denominator"); log("   integer coefficients bounded by 2^%.0f, %d primes"%(bits-2,len(pr))); res={t:np.zeros((len(pr),M6),dtype=np.int32) for t in tags}
    for z,p in enumerate(pr):
        PR[0]=p; hp=p//2
        def scal(f): v=f.numerator%p*pow(f.denominator%p,-1,p)%p; return float(v-p if v>hp else v)
        def mod(L): v=lmod(L,p); return np.where(v>hp,v-p,v)
        C=np.concatenate(list(ex.map(mod,CL)),axis=1).astype(float); nn=Nt%p; sgp=np.array([scal(F(int(a))*F(2)**int(b)) for a,b in zip(sm,se)]); i26=scal(F(1,2**26))
        for t,R in lhs(C,blocks(mod,scal,False),lambda t: middle(mod,scal,False,t),scal,False):
            R=red(R); r=poly(R); del R; U=tq[t].astype(float); U=red(U); U*=sgp[:,None]; red(U); U*=(sgp*1.)[None]; red(U); d=np.diagonal(U).copy(); U*=2; U[np.diag_indices(N)]=d; r=r-np.rint(np.fmod(poly(U),p))*i26; r=np.fmod(r,p); res[t][z]=np.mod(r*nn,p).astype(np.int32)
            if z==0 and t in (2,4): gg=np.zeros(D,bool); gg[s.good[t]]=True; bad=int((res[t][0][(~gg[m6]).sum(1)<=1]!=0).sum()); need(bad==0,f"identity {t}: {bad} nonzero coefficients (mod {p}) in degree <=1 of the moved coordinates")
        if z in (0,1) or z==len(pr)-1: log("   prime",z+1,"of",len(pr),"; peak %.2f"%peak())
    keep={}; M=math.prod(pr); cr=[M//p*pow(M//p,-1,p) for p in pr]; out=True
    for t in tags:
        v=np.zeros(M6,dtype=object)
        for z in range(len(pr)): v+=res[t][z].astype(object)*cr[z]
        v%=M; v=np.where(v>M//2,v-M,v); need(max(abs(int(v.max())),abs(int(v.min())))<=M//4,"CRT range"); r=np.array([float(a) for a in ((abs(v)<<100)//Nt+1)])*2.**-100*(1+1e-9); r[v==0]=0.; keep[str(t)]=np.array([hex(int(a)).encode() for a in v]) if save else None          # upper bound of |coefficient|
        g=np.zeros(D,bool)
        if t in (2,4): g[s.good[t]]=True
        low=(~g[m6]).sum(1); q=(~g[mi]).sum(1); need(not (v[low<=(1 if t in(2,4) else 0)]!=0).any(),f"identity {t}: nonzero coefficient in degree <=1 of the moved coordinates ({int((v[low<=1]!=0).sum())})")
        Qi=tq[t].astype(np.int64)+np.triu(tq[t],1).T; al=np.nonzero(q>=1)[0]; need(not Qi[q==0].any(),"q not supported on the reduced face")
        # bigraded polarisation of |r|
        fac=np.array([1,1,2,6,24,120,720],dtype=float)
        def mfac(m):        # product of factorials of the exponents
            o=np.ones(len(m)); run=np.ones(len(m))
            for c in range(1,m.shape[1]): run=np.where(m[:,c]==m[:,c-1],run+1,1.); o*=run
            return o
        d3=fac[3-q]*fac[q]/mfac(mi); d6=fac[6-low]*fac[low]/mfac(m6); sc=2.**(se.astype(float))*sm; gr=r/d6; al2=np.zeros(N); lam=np.zeros((4,4))
        for (a,b),w in {(1,1):1.,(1,2):.5,(2,1):.5,(2,2):1.,(2,3):.5,(3,2):.5,(3,3):1.}.items(): lam[a,b]=w
        def rows(c): return (gr[idx[c]]*lam[q[c]][:,q]*(d3/sc)[None]).sum(1)*(d3/sc)[c]
        al2=np.concatenate(list(ex.map(rows,ch)))*(1+1e-9); S=Qi[np.ix_(al,al)]; eps=.5*s.meta['eps'][str(t)]
        try: L=np.linalg.cholesky(S/2.**26-eps*np.eye(len(al)))
        except np.linalg.LinAlgError: need(False,f"identity {t}: q is not positive definite")
        Li=np.rint(L*2.**28).astype(np.int64); hi=Li>>14; lo=Li-(hi<<14); need(int(np.abs(hi).max())<2**20,"range"); need(float((Li.astype(float)**2).sum(1).max())<2.**61,"range"); hi=hi.astype(float); lo=lo.astype(float); hl=hi@lo.T; LL=((hi@hi.T).astype(np.int64)<<28)+((hl+hl.T).astype(np.int64)<<14)+(lo@lo.T).astype(np.int64); need(int(S.diagonal().max())<2**32,"range"); E1=(S<<30)-LL     # scale 2^56, all exact in int64
        dg=E1.diagonal().astype(object); sr=(np.abs(E1).astype(float).sum(1)*(1+1e-9)-np.abs(E1.diagonal()).astype(float)); surplus=float((np.array([float(x) for x in dg])*(1-1e-9)-sr).min())/2.**56; need(surplus>float(al2.max()),f"identity {t}: diagonal dominance surplus {surplus:.3e} against correction {al2.max():.3e}")
        log(f"6 identity {t}: size {len(al)}, nonzero residual coefficients {int((v!=0).sum())}, largest {r.max():.1e}; surplus {surplus:.3e} > correction row sum {al2.max():.3e}: VALID; peak {peak():.2f}"); del E1,LL,L,Li,hi,lo,S,Qi
    if save: np.savez_compressed(save,N=np.array([hex(Nt).encode()]),**keep); log('exact residual coefficients saved to',save)
def peak():
    import ctypes,ctypes.wintypes as w
    class M(ctypes.Structure): _fields_=[('cb',w.DWORD),('pf',w.DWORD)]+[(x,ctypes.c_size_t) for x in ('peak','ws','a','b','c','d','e','f')]
    m=M(); m.cb=ctypes.sizeof(M); k=ctypes.windll.kernel32; k.GetCurrentProcess.restype=w.HANDLE; k.K32GetProcessMemoryInfo.argtypes=[w.HANDLE,ctypes.c_void_p,w.DWORD]; k.K32GetProcessMemoryInfo(k.GetCurrentProcess(),ctypes.byref(m),m.cb); return m.peak/2**30
def guard(limit=3.9):
    import threading
    def go():
        while True:
            if peak()>limit: print('MEMORY GUARD: stop at',peak(),flush=True); os._exit(3)
            time.sleep(.3)
    threading.Thread(target=go,daemon=True).start()
if __name__=='__main__':
    guard()
    a=sys.argv[2:]; st='struct' in a or 'ident' not in a; idn='ident' in a or 'struct' not in a; tg=next((x[5:].split(',') for x in a if x.startswith('tags=')),['P','T','2','4']); tg=[x if x in 'PT' else int(x) for x in tg]; s=Cert(sys.argv[1],next((x[8:] for x in a if x.startswith('corrupt=')),None))
    if st: struct(s)
    if idn: ident(s,tg,next((x[5:] for x in a if x.startswith('save=')),None))
    log("peak GiB %.2f"%peak()); full=st and idn and set(tg)=={'P','T',2,4}
    log("VERDICT:","ACCEPTED (all steps): gap_(5,3)(w) >= gap_RW(w) for all w>=0, n=8" if full else f"partial run accepted: struct={st} ident={tg if idn else None}")
