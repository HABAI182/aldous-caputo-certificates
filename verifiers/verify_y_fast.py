"""FAST VARIANT of verify_y.py (same checks, same options).  Differences: (i) the Reynolds averages of step 4 use the prime 268435399 < 2^28 and a
multithreaded int64 kernel (numba); (ii) in step 5 tr S and tr(S(1-P_k)) are evaluated by smod.py (exact: multimodular with a proven bound), and
compared with the direct evaluation of verify_y.py at two points per identity.  verify_y.py itself stays the reference program.
DETERMINISTIC exact verifier for degree-4 certificates with a free cubic multiplier y (files written by ycert.py).
Derived from verify_det2.py (steps 1-5 keep their meaning); no floating point, no tolerance, no Schwartz-Zippel step.  The file is untrusted as to its
mathematical content (it is a pickle: do not open files from unknown sources).
 1 rho = V_mu: Coxeter relations, positive invariant diagonal form h, full character (Murnaghan-Nakayama).
 2 every Gram block symmetric positive definite, every weight positive  => S(x)>=0 and all slacks are sums of squares.
 3 tensors intertwine (entry by entry) => S(gx)=gS(x)g^T, S(x)1=0, SOS_P, SOS_T invariant under S_n, SOS_k under S_k x S_{n-k}.
 3y the multiplier.  The file supplies ONLY rational numbers delta and c(a,b,i).  The verifier defines
        y(x) = sum_{A,B} c(|A|,|B|,|A&B|) <x,P_A x> P_B x,     A,B in {empty set} or subsets of size 2..mu_1,
    with P_A the mean of rho over Sym(A), computed here from rho.  Since g P_A g^-1 = P_{gA} and <.,.> is invariant, y(gx)=g y(x) for all g.
    (Also tested directly, exactly, at integer points for all generators.)  y is a form of degree 3.
 4 unisolvence: the residuals
        (P) <y,x>-delta|x|^4-SOS_P   (T) tr S-<y,x>-SOS_T   (k) <y,L_[k]x>-tr(S L_[k])-SOS_k   (2<=k<=mu_1)
    are invariants of degree 4 of S_n, S_n, S_k x S_{n-k}.  Dimension by Molien; rank of evaluated Reynolds averages modulo a prime.  The averages are
    tested for invariance under the generators (guards against using the dual action).
 5 the residuals are computed exactly at all these points and are 0  => polynomial identities.
usage: verify_y.py file.pkl [part=struct | part=P,T,2,..] [slice=i/m] [corruptG:tag | corruptS | corruptC | corruptB | corruptY | corruptD]
Without part= everything is run.  part=struct runs steps 1-3; part=<tags> runs steps 1,4,5 for these identities; slice=i/m evaluates every m-th point
in step 5.  A certificate is verified when struct and all tags (all slices) pass for the same SHA-256."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('NUMBA_NUM_THREADS','16')
import paths
import sys,pickle,math,time,itertools,hashlib,numpy as np
from fractions import Fraction as F
from flint import fmpz,fmpz_mat,nmod_mat
import flint
flint.ctx.threads=8
from concurrent.futures import ThreadPoolExecutor
from numba import njit,prange
import smod
paths.guard()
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
    X=np.moveaxis(X,ax,0); Y=np.zeros((len(R),)+X.shape[1:],dtype=object)
    for i,r in enumerate(R):
        for j,v in r: Y[i]+=v*X[j]
    return np.moveaxis(Y,0,ax)
def T_sparse(R,nc):
    O=[[] for _ in range(nc)]
    for i,r in enumerate(R):
        for j,v in r: O[j].append((i,v))
    return O
def fm(A): return fmpz_mat(A.shape[0],A.shape[1],[int(v) for v in A.ravel()])
def fa(M): return np.array([int(v) for v in M.entries()],dtype=object).reshape(M.nrows(),M.ncols())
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
    h=[F(1)]
    for r in range(1,m+1): h.append(sum(ch[i]*h[r-i] for i in range(1,r+1))/r)
    return h[m]
def molien(la,comp,deg):
    """dim of degree-deg invariants of the Young subgroup comp on V_la"""
    tot=F(0)
    for cts in itertools.product(*[list(parts(b)) for b in comp]):
        ct=tuple(sorted(sum(cts,()),reverse=True)); tot+=hsym([0]+[MN(la,power(ct,j)) for j in range(1,deg+1)],deg)/math.prod(zee(c) for c in cts)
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
    """candidate seminormal matrices for the Young subgroup comp.  Only a GUESS for the transformation matrices: step 3 checks all that is used."""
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
    return R
# ---------- load
fn=sys.argv[1]; opt=sys.argv[2:]; raw=open(fn,'rb').read(); sha=hashlib.sha256(raw).hexdigest(); C=pickle.loads(raw); del raw; s=C['model']; Gr=C['gram']; mult_=C['multiplier']; del C
part=[o[5:].split(',') for o in opt if o.startswith('part=')]; part=part[0] if part else None; sl=[tuple(map(int,o[6:].split('/'))) for o in opt if o.startswith('slice=')]; sl=sl[0] if sl else (0,1)
known=('part=','slice=','corruptG:','corruptS','corruptC','corruptB','corruptY','corruptD'); need(all(o.startswith(known) for o in opt),"unknown option")
la,d,h,rho,hi=tuple(s['la']),s['d'],[F(v) for v in s['h']],s['rho'],[int(v) for v in s['hi']]; n=sum(la); D=len(h); sizes=list(range(2,la[0]+1)); blocks=[list(b) for b in s['blocks']]; lev=s['lev']; alltags=['P','T']+sizes
need(d==2 and set(lev)=={2},"degree"); need(all(all(isinstance(v,(int,F)) for v in r) for M in rho for r in M),"rational rho"); need(len(blocks)==len(Gr),"one Gram matrix per block"); struct=part is None or part==['struct']; tags=alltags if part is None else [] if part==['struct'] else [t for t in alltags if str(t) in part]; need(struct or len(tags)==len(part),"part")
GI=[(int(G[0]),G[1]) for G in Gr]; del Gr; delta=mult_['delta']; ytab=dict(mult_['table'])
for o in opt:
    if o.startswith('corruptG:'): q=[i for i,b in enumerate(blocks) if str(b[0])==o[9:]][-1]; L,g=GI[q]; g=g*10**9; g[0,0]+=g[0,0]//10**9; GI[q]=(L*10**9,g); log("control: Gram entry of the last block of tag",o[9:],"scaled by 1+1e-9")
    if o=='corruptS': L,g=GI[0]; need(blocks[0][0]=='S',"first block"); g=g*10**9; g[0,0]+=g[0,0]//10**9; GI[0]=(L*10**9,g); log("control: Gram entry of the first S block scaled by 1+1e-9")
    if o=='corruptC': nu=max(lev[2],key=lambda k:len(lev[2][k][0][0][1])); z=lev[2][nu][0][0][1]; z[0]=z[0][:4]+(z[0][4]+1,); log("control: one tensor entry of",nu,"changed by 1")
    if o=='corruptB': q=[i for i,b in enumerate(blocks) if b[0]==2][-1]; B=blocks[q][2][0][1]; t=tuple(np.argwhere(B!=0)[0]); B[t]+=1; log("control: one block tensor entry changed by 1")
    if o=='corruptY': ytab[4 if la[0]>=4 else 3,2,1]+=F(1,10**9); log("control: one entry of the multiplier table changed by 1e-9")
    if o=='corruptD': delta=delta*(1+F(1,10**9)); log("control: delta scaled by 1+1e-9")
log(f"loaded {os.path.basename(fn)} sha256={sha}: mu={la} dim={D} degree 2d={2*d} sizes {sizes}, {len(blocks)} blocks; part {part or 'ALL'} slice {sl}")
# ---------- 1 the module
I=eye(D); ok=min(h)>0
need(len(rho)==n-1 and all(len(M)==D and all(len(r)==D for r in M) for M in rho),"shape of rho")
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
# ---------- format, 2 positivity
sq=[lev[2][nu] for nu in lev[2]]; dim={}; mult={}
for nu,(Ls,sel) in lev[2].items():
    tot=0
    for lam,nz,(T,a) in Ls: need(lam==la and dim.get(nu,T)==T,"level format"); dim[nu]=T; tot+=a
    sel=list(range(tot)) if sel is None else [int(v) for v in sel]; need(all(0<=v<tot for v in sel),"selection"); mult[nu]=len(sel); lev[2][nu]=(Ls,sel)
for (ty,lab,pt,w,Qm),(L,G) in zip(blocks,GI):
    m=len(G); need(ty in ['S']+alltags and L>0 and all(isinstance(c,(int,F)) and c>0 for c in w) and G.shape==(m,m) and all(isinstance(v,int) for v in G.ravel()) and (G==G.T).all() and Qm.shape[1]==m,"block format")
    need(sum(B.shape[-1]*mult[nu] for nu,B in pt)==Qm.shape[0] and all(isinstance(v,int) for v in Qm.ravel()),"Q format")
need({b[0] for b in blocks}=={'S',*alltags},"tags present")
if struct:
    for (ty,lab,pt,w,Qm),(L,G) in zip(blocks,GI):
        m=len(G); sc=max(G[i,i] for i in range(m)); need(sc>0,"diagonal"); E=10**16
        # G*E/sc = floor + err, 0<=err<1 entrywise, err symmetric => err>=-m I;  A=floor-10m I >0  => G>0
        A=np.array([[int(G[i,j]*E//sc)-(10*m if i==j else 0) for j in range(m)] for i in range(m)],dtype=object); prev=1
        for k in range(m):
            need(A[k,k]>0,f"block {ty} {lab} positive definite")
            if k+1<m: A[k+1:,k+1:]=(A[k+1:,k+1:]*A[k,k]-np.outer(A[k+1:,k],A[k,k+1:]))//prev
            prev=A[k,k]
    log(f"2 OK: {len(GI)} Gram blocks (largest {max(len(g) for _,g in GI)}) exactly positive definite, weights positive")
# ---------- 3 structure
if struct:
    irr={}
    def Rn(nu):
        """transformation of the nu-features: f(gx)=R f(x), R=M^T (integer rows, denominator)"""
        if nu not in irr: M=young((nu,),(n,)); irr[nu]=[iscale(tr_(M[j])) for j in range(n-1)]
        return irr[nu]
    R1=[iscale(tr_(rho[j])) for j in range(n-1)]      # phi_v=hi_v x_v:  phi(gx)=rho^T phi(x) by invariance of h
    for j in range(n-1): need(all(F(hi[a])*rho[j][a][b]/hi[b]==rho[j][b][a] for a in range(D) for b in range(D)),"degree-1 covariants")
    cnt=0; nzt=0
    for nu,(Ls,sel) in lev[2].items():
        for lam,nz,(T,a) in Ls:
            X=np.zeros((T,D,D,a),dtype=object); nzt+=len(nz)
            for t,s_,v,b,c in nz: need(isinstance(c,int) and min(t,s_,v,b)>=0,"integer tensor"); X[t,s_,v,b]+=c
            for j in range(n-1):
                (RA,la_),(RN,ln_)=R1[j],Rn(nu)[j]; need(len(RN)==T,"dims"); S_=T_sparse(RA,D); lhs=app(S_,app(S_,X,1),2)*ln_; cnt+=1; need((lhs==app(RN,X,0)*(la_*la_)).all(),f"intertwining of tensor level 2 ->{nu} generator {j}")
    log("3 level-2 tensors intertwine",cnt)
    for ty,lab,pt,w,Qm in blocks:
        comp=(n,) if ty in('S','T','P') else (ty,n-ty); YM=young(lab,comp); W=[1/F(c) for c in w]; need(len(W)==len(next(iter(YM.values()))),"weights")
        for j in YM:
            nT=len(W); RL=tr_(YM[j])       # u(gx)=RL u(x);  need RL^T diag(W) RL = diag(W)
            need(all(sum(RL[t][a]*W[t]*RL[t][b] for t in range(nT) if RL[t][a] and RL[t][b])==(W[a] if a==b else 0) for a in range(nT) for b in range(nT)),"weights invariant"); RLi,ll=iscale(RL)
            for nu,B in pt:
                need(B.shape[0]==nT and B.shape[-2]==dim[nu] and B.ndim==(4 if ty=='S' else 3) and (ty!='S' or B.shape[1]==n) and all(isinstance(v,int) for v in B.ravel()),"block tensor"); RA,lA=Rn(nu)[j]; lhs=app(T_sparse(RA,dim[nu]),B,B.ndim-2)*ll; Y=B
                if ty=='S': z=list(range(n)); z[j],z[j+1]=j+1,j; Y=B[:,z]
                cnt+=1; need((lhs==app(RLi,Y,0)*lA).all(),f"intertwining of block {ty} {lab} generator {j}")
        if ty=='S':
            for nu,B in pt: need(not (B.sum(axis=1)!=0).any(),"S(x)1=0")
    log(f"3 OK: {cnt} exact intertwining identities ({nzt} tensor entries): S equivariant, S1=0, SOS_P, SOS_T, SOS_k invariant, as polynomial identities")
# ---------- 3y multiplier
need(isinstance(delta,(int,F)) and delta>0,"delta>0"); szs=[0]+sizes; sets=[()]+[A for k in sizes for A in itertools.combinations(range(n),k)]; types={(len(A),len(B),len(set(A)&set(B))) for A in sets for B in sets}
need(set(ytab)==types and all(isinstance(v,(int,F)) for v in ytab.values()),"multiplier table")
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
Pk={k:proj(k) for k in sizes}; PA={():I}
for k in sizes:
    need(mul(Pk[k],Pk[k])==Pk[k] and all(mul(rho[j],Pk[k])==Pk[k] for j in range(k-1)),"projection"); PA[tuple(range(k))]=Pk[k]; todo=[tuple(range(k))]
    while todo:
        A=todo.pop()
        for j in range(n-1):
            B=tuple(sorted({j:j+1,j+1:j}.get(a,a) for a in A))
            if B not in PA: PA[B]=mul(mul(rho[j],PA[A]),rho[j]); todo.append(B)
need(set(PA)==set(sets),"all sets"); LP=math.lcm(*[F(v).denominator for M in PA.values() for r in M for v in r]); PZ=[fm(np.array([[int(v*LP) for v in r] for r in PA[A]],dtype=object)) for A in sets]; Lh=math.lcm(*[v.denominator for v in h]); hz=np.array([int(v*Lh) for v in h],dtype=object); Lt_=math.lcm(*[F(v).denominator for v in ytab.values()])
CT=fm(np.array([[int(ytab[len(A),len(B),len(set(A)&set(B))]*Lt_) for A in sets] for B in sets],dtype=object)); ydn=LP*LP*Lh*Lt_     # y = integer vector / ydn
def ymul(X):
    """integer points (P x D) -> integer array Y with y(x)=Y/ydn"""
    XT=fm(X.T); PX=np.array([fa(M*XT).T for M in PZ],dtype=object); q=(PX*(X*hz)[None]).sum(axis=2); t=fa(CT*fm(q)); return (t[:,:,None]*PX).sum(axis=0)
rng=np.random.default_rng(20261226)
if struct:
    x0=rng.integers(-3,4,(2,D)).astype(object); Y0=ymul(x0); need((Y0!=0).any(),"y nonzero")
    for j in range(n-1): Ri,Lr=iscale(rho[j]); need((ymul(app(Ri,x0,1))==app(Ri,Y0,1)*Lr**2).all(),"y equivariant at test points")
    need((ymul(2*x0)==8*Y0).all(),"y cubic"); log(f"3y OK: y built from {len(sets)} projections and {len(ytab)} rational numbers; equivariant by construction and at test points; delta={delta}")
    if part==['struct']: print(f"VERDICT: steps 1-3 passed for sha256 {sha}",flush=True); sys.exit(0)
# ---------- 4 unisolvent points
p_=268435399; assert p_<2**28 and all(p_%q for q in range(2,16385)); assert D<=120; modp=lambda M: np.array([[F(v).numerator*pow(F(v).denominator,-1,p_)%p_ for v in r] for r in M],dtype=np.int64); rm=[modp(M) for M in rho]; hm=modp([h])[0]
def mmod(A,B): lo,hi_=B&0xffff,B>>16; return ((A@hi_%p_<<16)+A@lo)%p_       # exact: p<2^31, inner size < 2^15
def group(comp):
    g=[];o=0
    for b in comp: g+=range(o,o+b-1); o+=b
    seen={tuple(range(n)):np.eye(D,dtype=np.int64)}; todo=[tuple(range(n))]; nzr=[[np.nonzero(M[:,c])[0] for c in range(D)] for M in rm]
    while todo:
        q=todo.pop()
        for j in g:
            r=q[:j]+(q[j+1],q[j])+q[j+2:]
            if r not in seen: seen[r]=mmod(seen[q],rm[j]); todo.append(r)
    assert len(seen)==math.prod(math.factorial(b) for b in comp); return list(seen.values())
dims={t:molien(la,(n,) if t in('P','T') else (t,n-t),2*d) for t in tags}; log("4 invariant dimensions (Molien):",dims,f"  [all monomials: {math.comb(2*d+D-1,D-1)}]")
@njit(parallel=True)
def avg(Xc,GL,A,p):
    """A += (Xc@GL[g])^4 mod p, summed over g; residues < 2^28 and inner size <= 120, so the int64 sums stay below 2^63"""
    P,D=Xc.shape; m,_,K=GL.shape
    for i in prange(P):
        v=np.empty(K,np.int64)
        for g in range(m):
            v[:]=0
            for a in range(D):
                c=Xc[i,a]
                for j in range(K): v[j]+=c*GL[g,a,j]
            for j in range(K):
                w=v[j]%p; w=w*w%p; A[i,j]=(A[i,j]+w*w)%p
def rank_of(tag,X):
    full=tag in('P','T'); H=group((n-1,1) if full else (tag,n-tag)); cos=[np.eye(D,dtype=np.int64)]     # S_n = union of c_i S_{n-1}, c_i=s_i...s_{n-2} sends the last point to i
    if full:
        for i in range(n-2,-1,-1): cos.append(mmod(rm[i],cos[-1]))
    K=dims[tag]+8; Lf=rng.integers(0,p_,(D,K)); y0=rng.integers(0,p_,(1,D)); gens=range(n-1) if full else [j for j in range(n-1) if j!=tag-1]; Z=np.concatenate([X%p_,y0]+[mmod(y0,rm[j].T) for j in gens]).astype(np.int64); Xm=Z*hm%p_; A=np.zeros((len(Z),K),dtype=np.int64)
    for c in cos:
        Xc=mmod(Xm,c)
        for a in range(0,len(H),24): avg(np.ascontiguousarray(Xc),np.array([mmod(M,Lf) for M in H[a:a+24]]),A,p_)
    P=len(X); need((A[P:]==A[P]).all(),"Reynolds averages invariant under the generators"); return nmod_mat(P,K,[int(v) for v in A[:P].ravel()],p_).rank()
np_={}; pts={}
for t in tags:
    P=dims[t]+4; X=np.random.default_rng([7,alltags.index(t)]).integers(-2,3,(P,D)); r=rank_of(t,X); need(r==dims[t],f"unisolvence of {P} points for tag {t}: rank {r}"); np_[t]=P; pts[t]=X; log(f"4 OK tag {t}: {P} points, evaluation rank mod {p_} = {r} = dim of invariants => unisolvent; averages invariant")
# ---------- 5 exact evaluation
iu=np.triu_indices(D); pos=np.zeros((D,D),dtype=int); pos[iu]=np.arange(len(iu[0])); pos=np.maximum(pos,pos.T); LM={}
for nu,(Ls,sel) in lev[2].items():
    cols=[]
    for lam,nz,(T,a) in Ls:
        W=np.zeros((len(iu[0]),T,a),dtype=object)
        for t,s_,v,b,c in nz: W[pos[s_,v],t,b]+=c
        cols.append(W)
    W=np.concatenate(cols,axis=2)[:,:,sel]; LM[nu]=(fm(W.reshape(len(iu[0]),-1)),W.shape[1],W.shape[2])
def feats(X): x1=X*np.array(hi,dtype=object); mo=fm(x1[:,iu[0]]*x1[:,iu[1]]); return {nu:fa(mo*M).reshape(len(X),T,a) for nu,(M,T,a) in LM.items()}
def psi(q,f):
    ty,lab,pt,w,Qm=blocks[q]; o=[]
    for nu,B in pt:
        P,ds,m=f[nu].shape; Bm=fm(np.moveaxis(B,-2,-1).reshape(-1,ds)); Y=fa(fm(f[nu].transpose(0,2,1).reshape(P*m,ds))*Bm.transpose()).reshape((P,m)+B.shape[:-2]+(B.shape[-1],)); o.append(np.moveaxis(Y,1,-2).reshape((P,)+B.shape[:-2]+(-1,)))
    U=np.concatenate(o,axis=-1); sh=U.shape; return fa(fm(U.reshape(-1,sh[-1]))*fm(Qm)).reshape(sh[:-1]+(-1,))
own={t:[q for q,b in enumerate(blocks) if b[0]==t] for t in ['S']+tags}; GS={q:(GI[q][0],fm(GI[q][1])) for q in own['S']}
SMV=smod.SM(n,sizes,hi,lev[2],[blocks[q][2:] for q in own['S']],[GI[q] for q in own['S']],ThreadPoolExecutor(16))
for t in tags:
    X=pts[t][sl[0]::sl[1]].astype(object); L=fmpz(1)
    for q in own[t]: b=fmpz(GI[q][0]); L=L*(b//L.gcd(b))
    gv={}; tS,sS=SMV.values(X,log) if t!='P' else (None,None); Sx=(tS if t=='T' else sS[t]) if t!='P' else None
    for q in own[t]: Lq,g=GI[q]; m=len(g); r=L//fmpz(Lq); gv[q]=fmpz_mat(m*(m+1)//2,1,[fmpz(g[i,j])*r*(1 if i==j else 2) for i in range(m) for j in range(i,m)])
    wl=math.lcm(*[F(c).numerator for q in own[t] for c in blocks[q][3]]); bad=0
    for a0 in range(0,len(X),40):
        Xc=X[a0:a0+40]; P=len(Xc); f=feats(Xc); Y=ymul(Xc); N=[sum(a*v*v for a,v in zip(h,x)) for x in Xc.tolist()]
        if t in('P','T'): lhs=[F(int(v),ydn*Lh) for v in (Y*Xc*hz).sum(axis=1)]                     # <y,x>
        else: Ri,Lr=iscale(Pk[t]); lhs=[F(int(v),ydn*Lh*Lr) for v in (Y*(Xc*Lr-app(Ri,Xc,1))*hz).sum(axis=1)]     # <y,(1-P_[k])x>
        if t=='P': lhs=[a-delta*b*b for a,b in zip(lhs,N)]
        else:
            sg=1 if t=='T' else -1; lhs=[-sg*a for a in lhs]
            for p in range(P): lhs[p]+=sg*Sx[a0+p]
            if a0==0: keep=list(lhs); lhs=[a-sg*b for a,b in zip(lhs,Sx)]; Xf=Xc; fk=f; Xc=Xc[:2]; P=2; f={nu:v[:2] for nu,v in fk.items()}
            for q in own['S'] if a0==0 else []:            # T: tr S-<y,x> ;  k: <y,L x>-tr(S(1-P_k)), tr(S(1-P_k)) = sum_{i<k} S_ii - (1/k) sum_{i,j<k} S_ij on R^n
                U=psi(q,f); w=blocks[q][3]; lw=math.lcm(*[F(c).numerator for c in w]); wi=np.array([lw//F(c).numerator*F(c).denominator for c in w],dtype=object); Lq,g=GS[q]; m=U.shape[-1]; Z=U if t=='T' else np.concatenate([U[:,:,:t],U[:,:,:t].sum(axis=2)[:,:,None]],axis=2); V=fa(fm(Z.reshape(-1,m))*g).reshape(Z.shape); qd=((V*Z).sum(axis=3)*wi[None,:,None]).sum(axis=1)
                for p in range(P): lhs[p]+=sg*(F(int(sum(qd[p])),Lq*lw) if t=='T' else F(int(sum(qd[p,:t])*t-qd[p,t]),Lq*lw*t))
            if a0==0: need(lhs[:2]==keep[:2],'the two evaluations of S agree'); lhs=keep; Xc=Xf; P=len(Xc); f=fk
        tot=fmpz_mat(P,1)
        for q in own[t]:
            U=psi(q,f); w=blocks[q][3]; W=np.array([wl//F(c).numerator*F(c).denominator for c in w],dtype=object)[:,None]; m=U.shape[-1]; ix=[i*m+j for i in range(m) for j in range(i,m)]; ent=[]
            for p in range(P): E=(fm(U[p]*W).transpose()*fm(U[p])).entries(); ent+=[E[z] for z in ix]
            tot+=fmpz_mat(P,len(ix),ent)*gv[q]
        for p in range(P): bad+=fmpz(lhs[p].numerator)*L*wl!=tot[p,0]*fmpz(lhs[p].denominator)
    log(f"5 tag {t}: nonzero residuals {bad} of {len(X)} points (of {np_[t]}); bits of the Gram denominator {L.bit_length()}"); need(not bad,f"identity {t}: {bad} nonzero residuals")
if part is None and sl==(0,1): print(f"VERDICT: DETERMINISTICALLY VERIFIED degree-4 certificate with multiplier: gap_{la}(w) >= gap_RW(w) for all w>=0 supported on sizes {sizes}; sha256 {sha}",flush=True)
else: print(f"VERDICT: identities {tags} passed (steps 1,4,5; slice {sl[0]}/{sl[1]}) for sha256 {sha}",flush=True)
