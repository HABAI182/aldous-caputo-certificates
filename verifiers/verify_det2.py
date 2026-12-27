"""CORRECTED COPY of verify_det.py (step 4 used the transposed action; one-line fix in rank_of, marked FIX).  DETERMINISTIC exact verifier for the Phase-1 certificates exact3_*.pkl / exact3b_*.pkl  (no random-point / Schwartz-Zippel step).

Every step is a finite exact computation (python ints/Fractions, python-flint fmpz/nmod matrices).  The file is untrusted.
 1 rho = V_mu: Coxeter relations, invariant positive diagonal form h, full character (Murnaghan-Nakayama).
 2 Every Gram block is symmetric positive definite, every weight positive  => S(x)>=0 and every slack is a sum of squares.
 3 STRUCTURE.  The certificate polynomials are built from integer tensors C (level e-1 -> e) and B (level d -> block).  We check, entry by
   entry, that each tensor intertwines the generators of the relevant group.  By induction this proves, as polynomial identities in x,
       S(gx) = g S(x) g^T (g in S_n),  SOS_T is S_n-invariant,  SOS_k is S_k x S_{n-k}-invariant,   and S(x)1 = 0.
 4 UNISOLVENCE.  Hence the residual of identity T is an invariant of S_n, that of identity k an invariant of H_k = S_k x S_{n-k}, homogeneous of
   degree 2d.  dim Sym^{2d}(V*)^H is computed by Molien.  For explicit integer points x_1..x_P we exhibit invariants (Reynolds averages of powers of
   linear forms) whose evaluation matrix has rank = that dimension modulo a prime, hence over Q: the point set is unisolvent for invariants.
 5 EVALUATION.  Each residual is computed exactly at all these points and is 0  => it is the zero polynomial.
The random generators below only choose points/linear forms; correctness does not depend on them (a bad choice makes step 4 fail).
usage: verify_det.py file.pkl [corruptG | corruptC | corruptB] [only=T,2,...]"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys,pickle,math,time,itertools,numpy as np
from fractions import Fraction as F
from flint import fmpz,fmpz_mat,nmod_mat
class Model: pass
t0=time.time()
def log(*a): print(f"[{time.time()-t0:7.1f}s]",*a,flush=True)
def need(c,msg):
    if not c: log("FAILED:",msg); print("VERDICT: REJECTED -",msg,flush=True); sys.exit(1)
# ---------- small exact linear algebra
def mul(A,B):
    Bs=[[(j,v) for j,v in enumerate(r) if v] for r in B]; O=[]
    for r in A:
        o=[F(0)]*len(B[0])
        for k,a in enumerate(r):
            if a:
                for j,v in Bs[k]: o[j]+=a*v
        O.append(o)
    return O
def eye(D): return [[F(int(i==j)) for j in range(D)] for i in range(D)]
def tr_(A): return [list(r) for r in zip(*A)]
def iscale(M):
    """rational matrix -> (list of rows of nonzeros (j,int)), common denominator"""
    L=math.lcm(*[F(v).denominator for r in M for v in r]); return [[(j,int(v*L)) for j,v in enumerate(r) if v] for r in M],L
def app(R,X,ax):
    """apply sparse integer matrix R (rows of (j,val)) to axis ax of an object array: Y[..i..]=sum_j R[i][j] X[..j..]"""
    X=np.moveaxis(X,ax,0); Y=np.zeros((len(R),)+X.shape[1:],dtype=object)
    for i,r in enumerate(R):
        for j,v in r: Y[i]+=v*X[j]
    return np.moveaxis(Y,0,ax)
def T_sparse(R,nc):
    O=[[] for _ in range(nc)]
    for i,r in enumerate(R):
        for j,v in r: O[j].append((i,v))
    return O
# ---------- combinatorics
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def MN(la,ct):
    if not ct: return 1
    r=ct[0]; L=len(la); b=[la[i]+L-1-i for i in range(L)]; s=0
    for i in range(L):
        x=b[i]-r
        if x>=0 and x not in b:
            nb=sorted([x if y==b[i] else y for y in b],reverse=True); s+=(-1)**sum(1 for y in b if x<y<b[i])*MN(tuple(nb[k]-(L-1-k) for k in range(L)),ct[1:])
    return s
def zee(ct): return math.prod(k**ct.count(k)*math.factorial(ct.count(k)) for k in set(ct))
def power(ct,j): return tuple(sorted([c//math.gcd(c,j) for c in ct for _ in range(math.gcd(c,j))],reverse=True))
def hsym(ch,m):
    """complete homogeneous symmetric function from power sums ch[1..m]"""
    h=[F(1)]
    for r in range(1,m+1): h.append(sum(ch[i]*h[r-i] for i in range(1,r+1))/r)
    return h[m]
def molien(la,comp,deg):
    """dim of degree-deg invariants of the Young subgroup comp on V_la"""
    tot=F(0); cache={}
    for cts in itertools.product(*[list(parts(b)) for b in comp]):
        ct=tuple(sorted(sum(cts,()),reverse=True)); ch=[0]+[cache.setdefault(power(ct,j),None) or cache.__setitem__(power(ct,j),MN(la,power(ct,j))) or cache[power(ct,j)] for j in range(1,deg+1)]
        tot+=hsym(ch,deg)/math.prod(zee(c) for c in cts)
    assert tot.denominator==1; return int(tot)
def syt(la):
    if sum(la)==0: return [()]
    out=[]
    for i in range(len(la)):
        if i==len(la)-1 or la[i]>la[i+1]:
            mu=list(la); mu[i]-=1
            while mu and mu[-1]==0: mu.pop()
            out+=[t+(i,) for t in syt(tuple(mu))]
    return out
cont=lambda t,j: t[:j].count(t[j])-t[j]
swap=lambda t,j: t[:j]+(t[j+1],t[j])+t[j+2:]
def fsqrt(x):
    a,b=math.isqrt(x.numerator),math.isqrt(x.denominator); assert a*a==x.numerator and b*b==x.denominator; return F(a,b)
def young(lab,comp):
    """candidate seminormal matrices for the Young subgroup comp (same tableau order as the generator of the file).  Only a GUESS for the
    transformation matrices: step 3 checks everything that is used about them."""
    T0=tuple(syt(l)[0] for l in lab); c={T0:F(1)}; todo=[T0]
    while todo:
        t=todo.pop()
        for q,b in enumerate(comp):
            for j in range(b-1):
                a=cont(t[q],j+1)-cont(t[q],j)
                if abs(a)>1:
                    u=t[:q]+(swap(t[q],j),)+t[q+1:]
                    if u not in c: c[u]=c[t]*(1-F(1,a*a)); todo.append(u)
    T=list(c); ix={t:i for i,t in enumerate(T)}; R={}; off=0
    for q,b in enumerate(comp):
        for j in range(b-1):
            M=[[F(0)]*len(T) for _ in T]
            for t,i in ix.items():
                a=cont(t[q],j+1)-cont(t[q],j); M[i][i]=F(1,a)
                if abs(a)>1: u=t[:q]+(swap(t[q],j),)+t[q+1:]; M[ix[u]][i]=fsqrt((1-F(1,a*a))*c[t]/c[u])
            R[off+j]=M
        off+=b
    return R,[c[t] for t in T]
# ---------- load
fn=sys.argv[1]; opt=sys.argv[2:]; only=[o[5:].split(',') for o in opt if o.startswith('only=')]; C=pickle.load(open(fn,'rb')); s=C['model']; Gr=C['gram']; del C
if isinstance(s,dict): m_=Model(); m_.__dict__.update(s); s=m_
la,d,h,rho,hi=s.la,s.d,[F(v) for v in s.h],s.rho,[int(v) for v in s.hi]; n=sum(la); D=len(h); sizes=list(range(2,la[0]+1)); blocks=[list(b) for b in s.blocks]
need(all(all(isinstance(v,(int,F)) for v in r) for M in rho for r in M),"rational rho")
def toint(G):
    if isinstance(G,tuple): return int(G[0]),G[1]
    L=math.lcm(*[v.denominator for r in G for v in r]); return L,np.array([[v.numerator*(L//v.denominator) for v in r] for r in G],dtype=object)
GI=[toint(G) for G in Gr]; del Gr
if 'corruptG' in opt: L,g=GI[-1]; g=g*10**9; g[0,0]+=g[0,0]//10**9; GI[-1]=(L*10**9,g); log("control: Gram entry of the last block scaled by 1+1e-9")
if 'corruptC' in opt: e=max(s.lev); nu=max(s.lev[e],key=lambda k:len(s.lev[e][k][0][0][1])); z=s.lev[e][nu][0][0][1]; z[0]=z[0][:4]+(z[0][4]+1,); log("control: one tensor entry of level",e,nu,"changed by 1")
if 'corruptB' in opt: q=[i for i,b in enumerate(blocks) if b[0]==2][-1]; B=blocks[q][2][0][1]; t=tuple(np.argwhere(B!=0)[0]); B[t]+=1; log("control: one block tensor entry changed by 1")
log(f"loaded {fn}: mu={la} dim={D} degree 2d={2*d} sizes {sizes}, {len(blocks)} blocks")
# ---------- 1 the module
I=eye(D); ok=min(h)>0
for j in range(n-1):
    ok&=mul(rho[j],rho[j])==I and all(rho[j][a][b]*h[a]==rho[j][b][a]*h[b] for a in range(D) for b in range(D))
    if j<n-2: ok&=mul(mul(rho[j],rho[j+1]),rho[j])==mul(mul(rho[j+1],rho[j]),rho[j+1])
    for i in range(j+2,n-1): ok&=mul(rho[i],rho[j])==mul(rho[j],rho[i])
for ct in parts(n):
    M=I; p=0
    for c in ct:
        for j in range(p,p+c-1): M=mul(M,rho[j])
        p+=c
    ok&=sum(M[i][i] for i in range(D))==MN(la,ct)
need(ok,"representation"); need(all(a*h[0]==F(hi[0])*b for a,b in zip(hi,h)) and hi[0]>0,"hi proportional to h"); log("1 OK: Coxeter relations, positive invariant form, full character of",la)
# ---------- 2 positivity
for (ty,lab,pt,w,Qm),(L,G) in zip(blocks,GI):
    m=len(G); need(ty in ['S','T']+sizes and L>0 and all(c>0 for c in w) and (G==G.T).all() and Qm.shape[1]==m,"block format"); sc=max(G[i,i] for i in range(m)); need(sc>0,"diagonal"); E=10**16
    # G*E/sc = floor + err, 0<=err<1 entrywise, err symmetric => err>=-m I;  A=floor-10m I >0  => G>0
    A=np.array([[int(G[i,j]*E//sc)-(10*m if i==j else 0) for j in range(m)] for i in range(m)],dtype=object); prev=1
    for k in range(m):
        need(A[k,k]>0,f"block {ty} {lab} positive definite")
        if k+1<m: A[k+1:,k+1:]=(A[k+1:,k+1:]*A[k,k]-np.outer(A[k+1:,k],A[k,k+1:]))//prev
        prev=A[k,k]
need({b[0] for b in blocks}=={'S','T',*sizes},"tags present"); log(f"2 OK: {len(GI)} Gram blocks (largest {max(len(g) for _,g in GI)}) exactly positive definite, weights positive")
# ---------- 3 structure
irr={}
def Rn(nu):
    """transformation of the nu-features: f(gx)=R f(x), R=M^T (integer rows, denominator)"""
    if nu not in irr: M,_=young((nu,),(n,)); irr[nu]=[iscale(tr_(M[j])) for j in range(n-1)]
    return irr[nu]
R1=[iscale(tr_(rho[j])) for j in range(n-1)]         # phi_v=hi_v x_v:  phi(gx)=diag(h)rho diag(h)^-1 phi(x)=rho^T phi(x) by invariance of h
for j in range(n-1): need(all(F(hi[a])*rho[j][a][b]/hi[b]==rho[j][b][a] for a in range(D) for b in range(D)),"degree-1 covariants")
irr[la]=R1; dim={la:D}; mult={la:1}; cnt=0; nzt=0
for e in range(2,d+1):
    nd={}; nm={}
    for nu,(Ls,sel) in s.lev[e].items():
        sel=list(range(sum(mult[lam]*sh[1] for lam,_,sh in Ls))) if sel is None else [int(v) for v in sel]; tot=0; Tn=None
        for lam,nz,(T,a) in Ls:
            need(lam in dim and (Tn is None or Tn==T),"level format"); Tn=T; X=np.zeros((T,dim[lam],D,a),dtype=object); nzt+=len(nz)
            for t,s_,v,b,c in nz: need(isinstance(c,int),"integer tensor"); X[t,s_,v,b]+=c
            for j in range(n-1):
                (RA,la_),(RB,lb_),(RN,ln_)=(R1 if lam==la else Rn(lam))[j],R1[j],Rn(nu)[j]; need(len(RN)==T and len(RA)==dim[lam],"dims")
                lhs=app(T_sparse(RB,D),app(T_sparse(RA,dim[lam]),X,1),2)*ln_; rhs=app(RN,X,0)*(la_*lb_); cnt+=1; need((lhs==rhs).all(),f"intertwining of tensor level {e} {lam}->{nu} generator {j}")
            tot+=mult[lam]*a
        need(all(0<=v<tot for v in sel),"selection"); nd[nu]=Tn; nm[nu]=len(sel); s.lev[e][nu]=(Ls,sel)
    dim,mult=nd,nm
Rf=lambda nu,j: (R1 if d==1 else Rn(nu))[j]
for ty,lab,pt,w,Qm in blocks:
    comp=(n,) if ty in('S','T') else (ty,n-ty); YM,_=young(lab,comp); W=[1/F(c) for c in w]; gens=list(YM); need(len(W)==len(next(iter(YM.values()))),"weights")
    need(sum(B.shape[-1]*mult[nu] for nu,B in pt)==Qm.shape[0] and all(isinstance(v,int) for v in Qm.ravel()),"Q format")
    for j in gens:
        M=YM[j]; nT=len(W); RL=tr_(M)       # u(gx)=RL u(x);  need RL^T diag(W) RL = diag(W)
        need(all(sum(RL[t][a]*W[t]*RL[t][b] for t in range(nT) if RL[t][a] and RL[t][b])==(W[a] if a==b else 0) for a in range(nT) for b in range(nT)),"weights invariant"); RLi,ll=iscale(RL)
        for nu,B in pt:
            need(B.shape[0]==nT and B.shape[-2]==dim[nu] and (ty!='S' or B.shape[1]==n) and all(isinstance(v,int) for v in B.ravel()),"block tensor"); RA,lA=Rf(nu,j); lhs=app(T_sparse(RA,dim[nu]),B,B.ndim-2)*ll; Y=B
            if ty=='S': z=list(range(n)); z[j],z[j+1]=j+1,j; Y=B[:,z]
            cnt+=1; need((lhs==app(RLi,Y,0)*lA).all(),f"intertwining of block {ty} {lab} generator {j}")
    if ty=='S':
        for nu,B in pt: need(not (B.sum(axis=1)!=0).any(),"S(x)1=0")
log(f"3 OK: {cnt} exact intertwining identities ({nzt} level-tensor entries): S equivariant, S1=0, SOS_T and SOS_k invariant, as polynomial identities")
# ---------- 4 unisolvent points
p_=2147483629; assert all(p_%q for q in range(2,46342))
rm=[np.array([[v.numerator*pow(v.denominator,-1,p_)%p_ for v in map(F,r)] for r in M],dtype=np.int64) for M in rho]
def mmod(A,B):      # exact product mod p<2^31 by splitting into 16-bit halves (float64-free, int64 safe for inner size < 2^15)
    lo,hi_=B&0xffff,B>>16; return ((A@hi_%p_<<16)+A@lo)%p_ if A.shape[1]<2**15 else None
def group(comp):
    g=[];o=0
    for b in comp: g+=range(o,o+b-1); o+=b
    E=np.eye(D,dtype=np.int64); seen={tuple(range(n)):E}; todo=[tuple(range(n))]
    while todo:
        q=todo.pop()
        for j in g:
            r=q[:j]+(q[j+1],q[j])+q[j+2:]
            if r not in seen: seen[r]=mmod(seen[q],rm[j]); todo.append(r)
    assert len(seen)==math.prod(math.factorial(b) for b in comp); return list(seen.values())
rng=np.random.default_rng(20261225); tags=[t for t in ['T']+sizes if not only or str(t) in only[0]]; dims={t:molien(la,(n,) if t=='T' else (t,n-t),2*d) for t in tags}; log("4 invariant dimensions (Molien):",dims,f"  [all monomials: {math.comb(2*d+D-1,D-1)}]")
def rank_of(tag,X):
    H=group((n,) if tag=='T' else (tag,n-tag)); P=len(X); K=dims[tag]+8; Lf=rng.integers(0,p_,(D,K)); A=np.zeros((P,K),dtype=np.int64); Xm=X%p_*np.array([v.numerator*pow(v.denominator,-1,p_)%p_ for v in h],dtype=np.int64)%p_  # FIX: x^T H rho(g) l is invariant under x->rho x
    for M in H:
        V=mmod(mmod(Xm,M),Lf); W=V
        for _ in range(2*d-1): W=W*V%p_
        A=(A+W)%p_
    return nmod_mat(P,K,[int(v) for v in A.ravel()],p_).rank()
Pm=max(dims.values())+12; X=rng.integers(-2,3,(4*Pm,D)); X=np.unique(X,axis=0); X=X[rng.permutation(len(X))][:Pm]; need(len(X)==Pm,"points"); np_={}
for t in tags:
    P=dims[t]+(4 if dims[t]>40 else 12); r=rank_of(t,X[:P]); need(r==dims[t],f"unisolvence of {P} points for tag {t}: rank {r}"); np_[t]=P; log(f"4 OK tag {t}: {P} points, evaluation rank mod {p_} = {r} = dim of invariants => unisolvent")
# ---------- 5 exact evaluation
def fm(A): return fmpz_mat(A.shape[0],A.shape[1],[int(v) for v in A.ravel()])
def fa(M): return np.array([int(v) for v in M.entries()],dtype=object).reshape(M.nrows(),M.ncols())
def feats(X):
    x1=X.astype(object)*np.array(hi,dtype=object); f={la:x1[:,:,None]}
    for e in range(2,d+1):
        g={}
        for nu,(Ls,sel) in s.lev[e].items():
            cols=[]
            for lam,nz,(T,a) in Ls:
                fl=f[lam]; o=np.zeros((T,a,len(X),fl.shape[2]),dtype=object); pre={}
                for t,s_,v,b,c in nz:
                    if (s_,v) not in pre: pre[s_,v]=fl[:,s_,:]*x1[:,v][:,None]
                    o[t,b]+=c*pre[s_,v]
                cols.append(o.transpose(2,0,3,1).reshape(len(X),T,-1))
            g[nu]=np.concatenate(cols,axis=2)[:,:,sel]
        f=g
    return f
def psi(q,f):
    ty,lab,pt,w,Qm=blocks[q]; o=[]
    for nu,B in pt:
        P,ds,m=f[nu].shape; Bm=fm(np.moveaxis(B,-2,-1).reshape(-1,ds)); Y=fa(fm(f[nu].transpose(0,2,1).reshape(P*m,ds))*Bm.transpose()).reshape((P,m)+B.shape[:-2]+(B.shape[-1],)); o.append(np.moveaxis(Y,1,-2).reshape((P,)+B.shape[:-2]+(-1,)))
    U=np.concatenate(o,axis=-1); sh=U.shape; return fa(fm(U.reshape(-1,sh[-1]))*fm(Qm)).reshape(sh[:-1]+(-1,))
def proj(k):
    M=I
    for q in range(2,k+1):      # P_q = P_{q-1} (1+sum_i (i q))/q
        A=[r[:] for r in I]
        for i in range(q-1):
            T=rho[q-2]
            for l in range(q-3,i-1,-1): T=mul(mul(rho[l],T),rho[l])
            A=[[a+b for a,b in zip(x,y)] for x,y in zip(A,T)]
        M=mul(M,[[a/q for a in r] for r in A])
    return M
Pk={k:proj(k) for k in sizes if k in tags}; own={t:[q for q,b in enumerate(blocks) if b[0]==t] for t in ['S']+tags}; Lt={}; gv={}
for t in tags:
    L=fmpz(1)
    for q in own[t]: b=fmpz(GI[q][0]); L=L*(b//L.gcd(b))
    Lt[t]=L
    for q in own[t]:
        Lq,g=GI[q]; m=len(g); r=L//fmpz(Lq); gv[q]=fmpz_mat(m*(m+1)//2,1,[fmpz(g[i,j])*r*(1 if i==j else 2) for i in range(m) for j in range(i,m)])
log("5 Gram vectors ready; bits of common denominators",{t:Lt[t].bit_length() for t in tags}); GS={q:(GI[q][0],fm(GI[q][1])) for q in own['S']}; del GI
wl={t:math.lcm(*[F(c).numerator for q in own[t] for c in blocks[q][3]]) for t in tags}; bad={t:0 for t in tags}; done=0; ch=40; tm=[0.]*4
for a0 in range(0,max(np_.values()),ch):
    Xc=X[a0:a0+ch]; act=[t for t in tags if a0<np_[t]]; t1=time.time(); f=feats(Xc); P=len(Xc); t2=time.time(); tm[0]+=t2-t1; trS=[F(0)]*P; sub={k:[F(0)]*P for k in act if k!='T'}
    for q in own['S']:
        U=psi(q,f); w=blocks[q][3]; lw=math.lcm(*[F(c).numerator for c in w]); wi=np.array([lw//F(c).numerator*F(c).denominator for c in w],dtype=object); Lq,g=GS[q]; pre=np.cumsum(U,axis=2); m=U.shape[-1]; ks=list(sub); Z=np.concatenate([U]+[pre[:,:,k-1:k] for k in ks],axis=2); V=fa(fm(Z.reshape(-1,m))*g).reshape(Z.shape); qd=((V*Z).sum(axis=3)*wi[None,:,None]).sum(axis=1)     # P x (n+len ks)
        for p in range(P):
            trS[p]+=F(int(sum(qd[p,:n])),Lq*lw)
            for z,k in enumerate(ks): sub[k][p]+=F(int(sum(qd[p,:k])*k-qd[p,n+z]),Lq*lw*k)
    t3=time.time(); tm[1]+=t3-t2; xl=[[int(v) for v in x] for x in Xc]; N=[sum(a*v*v for a,v in zip(h,x)) for x in xl]
    for t in act:
        Pt=min(P,np_[t]-a0); tot=fmpz_mat(Pt,1)
        for q in own[t]:
            t4=time.time(); U=psi(q,{nu:f[nu][:Pt] for nu,_ in blocks[q][2]}); w=blocks[q][3]; W=[wl[t]//F(c).numerator*F(c).denominator for c in w]; m=U.shape[-1]; ix=[i*m+j for i in range(m) for j in range(i,m)]; ent=[]
            for p in range(Pt): A=fm(U[p]); E=(fm(U[p]*np.array(W,dtype=object)[:,None]).transpose()*A).entries(); ent+=[E[z] for z in ix]
            t5=time.time(); tot+=fmpz_mat(Pt,len(ix),ent)*gv[q]; tm[2]+=t5-t4; tm[3]+=time.time()-t5
        for p in range(Pt):
            if t=='T': lhs=trS[p]-N[p]**d
            else: Px=[sum(a*v for a,v in zip(r,xl[p]) if a) for r in Pk[t]]; lhs=N[p]**(d-1)*(N[p]-sum(a*u*v for a,u,v in zip(h,Px,xl[p])))-sub[t][p]
            lhs=F(lhs); bad[t]+=fmpz(lhs.numerator)*Lt[t]*wl[t]!=tot[p,0]*fmpz(lhs.denominator)
    done+=P
    if a0==0 or (a0//ch)%5==4: log(f"  {done} points, nonzero residuals {bad}; time features/S/slack/bigmul {[round(v) for v in tm]}")
need(not any(bad.values()),f"nonzero residuals {bad}"); log("5 OK: residuals vanish at all points",np_)
print("VERDICT:",f"DETERMINISTICALLY VERIFIED degree-{2*d} certificate: gap_{la}(w) >= gap_RW(w) for all w>=0 supported on sizes {sizes}" if not only else f"identities {tags} deterministically verified (partial run)",flush=True)
