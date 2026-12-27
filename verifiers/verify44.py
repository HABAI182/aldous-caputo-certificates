"""DETERMINISTIC exact verifier for the degree-6 certificate of V_mu, mu=(4,4), n=8 (file written by roundg.py merge).
Input: gzipped JSON containing only integers, fractions and index lists.  Imports nothing from the generator; no floating point, no tolerance.
Steps 1, 2 and the combinatorial helpers are adapted from verify_y.py.
 1 rho: Coxeter relations, positive invariant diagonal form h, full character (Murnaghan-Nakayama) => rho = V_mu.
   P_[k] = mean of rho over Sym([k]), computed from rho.  Checks: P_[5]=P_[6]=P_[7]=P_[8]=0; L_[3] = (2/3) sum_{pairs B in [3]} L_B on V_mu and on R^8.
 2 all S and slack Gram matrices positive definite; symmetric part of every multiplier matrix C^nu positive definite; all weights positive.
 3 cubic forms f_nu,t,a(x) = sum_m E[m;t,a] x^m satisfy f_nu(rho_j x) = R_j f_nu(x) with R_j orthogonal for diag(1/w_nu); block tensors intertwine
   => S(gx)=gS(x)g^T, S(x)1=0, S(x)>=0, SOS_T invariant under S_n, SOS_k invariant under S_k x S_{n-k}.
   Multiplier: <y(x),z> = sum_nu sum_ab C^nu_ab sum_t f_nu,t,a(x) Df_nu,t,b(x)[z]/w_nu,t defines an equivariant quintic y: V->V.
   <y,x> = 3 sum C^nu_ab f_a f_b/w >= 0, and > 0 for x != 0 because the 560 forms f span all cubics (rank modulo a prime).
 4 unisolvence: the residuals (T) tr S-<y,x>-SOS_T and (k) <y,L_[k]x>-tr(S L_[k])-SOS_k (k=2,4) are invariants of degree 6 of S_n, S_k x S_{n-k}.
   Dimension by Molien = rank of evaluated Reynolds averages modulo a prime at the chosen points.
 5 all residuals vanish exactly at these points => polynomial identities.
Conclusion (see report): <y,L_A x> >= tr(S L_A) for |A| in {2,3,4}, tr S >= <y,x> > 0; sets with |A|>=5 act as 1 on V_mu and as at most 1 on R^8 (size reduction).  Hence gap_mu >= gap_RW.
usage: verify44.py cert.json.gz [part=struct | part=T,2,..] [slice=i/m] [corruptG:tag | corruptS | corruptC | corruptE | corruptB]"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import sys,gzip,json,math,time,itertools,hashlib,numpy as np,flint
from fractions import Fraction as F
from flint import fmpz,fmpz_mat,nmod_mat
flint.ctx.threads=1; t0=time.time()
def log(*a): print(f"[{time.time()-t0:7.1f}s]",*a,flush=True)
def need(c,msg):
    if not c: log("FAILED:",msg); print("VERDICT: REJECTED -",msg,flush=True); sys.exit(1)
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
def iscale(M): L=math.lcm(*[F(v).denominator for r in M for v in r]); return [[(j,int(v*L)) for j,v in enumerate(r) if v] for r in M],L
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
def fsqrt(x): a,b=math.isqrt(x.numerator),math.isqrt(x.denominator); assert a*a==x.numerator and b*b==x.denominator; return F(a,b)
def young(lab,comp):
    """candidate transformation matrices for the Young subgroup comp; only a guess, everything that is used is checked in step 3"""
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
def bareiss(A):
    A=A.copy(); m=len(A); prev=1
    for k in range(m):
        if not A[k,k]>0: return False
        if k+1<m: A[k+1:,k+1:]=(A[k+1:,k+1:]*A[k,k]-np.outer(A[k+1:,k],A[k,k+1:]))//prev
        prev=A[k,k]
    return True
def posdef(G):
    """exact: G*E/sc = floor + err with 0<=err<1 entrywise, so floor-10m > 0 implies G > 0; fallback: Bareiss on G itself"""
    m=len(G); sc=max(G[i,i] for i in range(m)); E=10**16
    if sc<=0: return False
    return bareiss(np.array([[int(G[i,j]*E//sc)-(10*m if i==j else 0) for j in range(m)] for i in range(m)],dtype=object)) or (max(int(abs(v)).bit_length() for v in G.ravel())<4000 and bareiss(G))
# ---------- load
fn=sys.argv[1]; opt=sys.argv[2:]; raw=open(fn,'rb').read(); sha=hashlib.sha256(raw).hexdigest(); J=json.loads(gzip.decompress(raw)); del raw
part=[o[5:].split(',') for o in opt if o.startswith('part=')]; part=part[0] if part else None; sl=[tuple(map(int,o[6:].split('/'))) for o in opt if o.startswith('slice=')]; sl=sl[0] if sl else (0,1)
need(all(o.startswith(('part=','slice=','corruptG:','corruptS','corruptC','corruptE','corruptB')) for o in opt),"unknown option")
la=tuple(J['shape']); n=sum(la); h=[F(v) for v in J['h']]; D=len(h); rho=[[[F(v) for v in r] for r in M] for M in J['rho']]; sizes=J['sizes']; need(la==(4,4) and sizes==[2,4] and J['format']=='AC-freey-v1' and J['degree']==6,"shape, sizes, format"); alltags=['T']+sizes; struct=part is None or part==['struct']; tags=alltags if part is None else [] if part==['struct'] else [t for t in alltags if str(t) in part]; need(struct or len(tags)==len(part),"part")
hx=lambda s: int(s,16)
def dense(A):
    sh=tuple(A['shape']); Z=np.zeros(math.prod(sh),dtype=object); need(len(A['ix'])==len(A['v'])==len(set(A['ix'])) and all(0<=i<len(Z) for i in A['ix']),"sparse array"); Z[A['ix']]=[hx(v) for v in A['v']]; return Z.reshape(sh)
mon=[tuple(t) for t in J['monomials']]; need(mon==list(itertools.combinations_with_replacement(range(D),3)),"monomials"); mix={t:i for i,t in enumerate(mon)}; mi=np.array(mon)
key=lambda s: tuple(map(int,s.split(','))); E={key(k):dense(v['E']) for k,v in J['covariants'].items()}; wn={key(k):[F(c) for c in v['w']] for k,v in J['covariants'].items()}; CM={key(k):(hx(v['den']),np.array([[hx(c) for c in r] for r in v['C']],dtype=object)) for k,v in J['multiplier'].items()}; blocks=[]; GI=[]
for b in J['blocks']:
    ty=b['tag'] if b['tag'] in('S','T') else int(b['tag']); m=len(b['G']); G=np.zeros((m,m),dtype=object)
    for i,r in enumerate(b['G']):
        need(len(r)==i+1,"Gram format")
        for j,v in enumerate(r): G[i,j]=G[j,i]=hx(v)
    blocks.append((ty,tuple(map(tuple,b['label'])),[(key(p['nu']),dense(p['B'])) for p in b['parts']],[F(c) for c in b['w']],np.array([[hx(v) for v in r] for r in b['K']],dtype=object))); GI.append((hx(b['den']),G))
del J
for o in opt:
    if o.startswith('corruptG:') or o=='corruptS': tg='S' if o=='corruptS' else o[9:]; q=[i for i,b in enumerate(blocks) if str(b[0])==tg][-1]; L,g=GI[q]; g=g*10**9; g[0,0]+=g[0,0]//10**9; GI[q]=(L*10**9,g); log("control: one Gram entry of tag",tg,"scaled by 1+1e-9")
    if o=='corruptC': nu=max(CM,key=lambda k:len(CM[k][1])); L,Z=CM[nu]; Z=Z*10**9; Z[0,1]+=Z[0,1]//10**9; CM[nu]=(L*10**9,Z); log("control: one multiplier entry of",nu,"scaled by 1+1e-9")
    if o=='corruptE': nu=max(E,key=lambda k:E[k].size); t=tuple(np.argwhere(E[nu]!=0)[0]); E[nu][t]+=1; log("control: one covariant coefficient changed by 1")
    if o=='corruptB': q=[i for i,b in enumerate(blocks) if b[0]==2][-1]; B=blocks[q][2][0][1]; t=tuple(np.argwhere(B!=0)[0]); B[t]+=1; log("control: one block tensor entry changed by 1")
log(f"loaded {os.path.basename(fn)} sha256={sha}: mu={la} dim={D}, {len(blocks)} blocks, sizes {sizes}; part {part or 'ALL'} slice {sl}")
# ---------- 1 module
I=eye(D); ok=min(h)>0; need(len(rho)==n-1 and all(len(M)==D and all(len(r)==D for r in M) for M in rho),"shape of rho")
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
need(ok,"representation")
def proj(k,R,Id):
    M=Id
    for q in range(2,k+1):      # mean over Sym([q]) = mean over Sym([q-1]) * (1+sum_i (i q))/q
        A=[r[:] for r in Id]
        for i in range(q-1):
            T=R[q-2]
            for l in range(q-3,i-1,-1): T=mul(mul(R[l],T),R[l])
            A=[[a+b for a,b in zip(x,y)] for x,y in zip(A,T)]
        M=mul(M,[[a/q for a in r] for r in A])
    return M
Pk={k:proj(k,rho,I) for k in range(2,n+1)}
for k in Pk: need(mul(Pk[k],Pk[k])==Pk[k] and all(mul(rho[j],Pk[k])==Pk[k]==mul(Pk[k],rho[j]) for j in range(k-1)),"projection")
need(not any(v for k in (5,6,7,8) for r in Pk[k] for v in r),"P_[5]=...=P_[8]=0 on V")
for k in Pk: need(sum(Pk[k][a][a] for a in range(D))==molien(la,(k,)+(1,)*(n-k),1),f"dimension of the fixed space of Sym([{k}])")
In=eye(n); prm=[[[F(int(b=={j:j+1,j+1:j}.get(a,a))) for b in range(n)] for a in range(n)] for j in range(n-1)]
for R,Id in ((rho,I),(prm,In)):          # L_[3] = (2/3)(L_12+L_23+L_13)
    P3=proj(3,R,Id); t13=mul(mul(R[0],R[1]),R[0]); need(all(Id[a][b]-P3[a][b]==F(2,3)*sum((Id[a][b]-T[a][b])/2 for T in (R[0],R[1],t13)) for a in range(len(Id)) for b in range(len(Id))),"size 3 reduction")
mask={}
for k in sizes: need(all(Pk[k][a][b]==0 or (a==b and Pk[k][a][a]==1) for a in range(D) for b in range(D)),"P_[k] diagonal 0/1"); mask[k]=np.array([1-int(Pk[k][a][a]) for a in range(D)])
mask['T']=np.ones(D,dtype=int); log("1 OK: V_(4,4) (Coxeter, invariant form, character); fixed-space dimensions of Sym([k])",{k:int(sum(Pk[k][a][a] for a in range(D))) for k in Pk},"; P_[5..8]=0; L_[3]=(2/3) sum of pair terms on V and on R^8")
# ---------- format, 2 positivity
dim={nu:e.shape[1] for nu,e in E.items()}; mult={nu:e.shape[2] for nu,e in E.items()}; need(set(CM)==set(E)==set(wn) and all(e.shape[0]==len(mon) and len(wn[nu])==dim[nu] and min(wn[nu])>0 and CM[nu][1].shape==(mult[nu],mult[nu]) and CM[nu][0]>0 for nu,e in E.items()),"covariant format"); need({b[0] for b in blocks}=={'S',*alltags},"tags present")
for (ty,lab,pt,w,K),(L,G) in zip(blocks,GI): need(L>0 and min(w)>0 and K.shape==(sum(B.shape[-1]*mult[nu] for nu,B in pt),len(G)),"block format")
if struct:
    for (ty,lab,pt,w,K),(L,G) in zip(blocks,GI): need(posdef(G),f"block {ty} {lab} positive definite")
    for nu,(L,Z) in CM.items(): need(bareiss(Z+Z.T),f"symmetric part of C {nu} positive definite")
    log(f"2 OK: {len(GI)} Gram blocks (largest {max(len(g) for _,g in GI)}) and {len(CM)} multiplier matrices exactly positive definite, weights positive")
# ---------- 3 structure
if struct:
    irr={nu:young((nu,),(n,)) for nu in E}; cnt=0
    def RN(nu,j): return iscale(tr_(irr[nu][j]))
    need(sum(dim[nu]*mult[nu] for nu in E)==len(mon),"number of covariants"); p_=2147483629; need(nmod_mat(len(mon),len(mon),[int(v)%p_ for v in np.concatenate([e.reshape(len(mon),-1) for e in E.values()],axis=1).ravel()],p_).rank()==len(mon),"covariants span all cubics"); log(f"3 the {len(mon)} cubic covariants are linearly independent")
    for j in range(n-1):
        rs,lr=iscale(rho[j]); sub=[[] for _ in mon]        # x^m(rho x) lr^3 = sum_m' sub[m'] ...
        for z,(a,b,c) in enumerate(mon):
            acc={}
            for u,x in rs[a]:
                for v,y in rs[b]:
                    for w,t in rs[c]: k=mix[tuple(sorted((u,v,w)))]; acc[k]=acc.get(k,0)+x*y*t
            for k,v in acc.items():
                if v: sub[k].append((z,v))
        for nu,e in E.items():
            M,ln=RN(nu,j); need(len(M)==dim[nu],"dims"); cnt+=1; need((app(sub,e,0)*ln==app(M,e,1)*lr**3).all(),f"covariant {nu} generator {j}")
            W=[1/v for v in wn[nu]]; R=tr_(irr[nu][j]); need(all(sum(R[t][a]*W[t]*R[t][b] for t in range(dim[nu]) if R[t][a] and R[t][b])==(W[a] if a==b else 0) for a in range(dim[nu]) for b in range(dim[nu])),"covariant weights invariant")
    log("3 cubic covariants intertwine:",cnt,"identities; multiplier y equivariant")
    for ty,lab,pt,w,K in blocks:
        comp=(n,) if ty in('S','T') else (ty,n-ty); YM=young(lab,comp); W=[1/c for c in w]; need(len(W)==len(next(iter(YM.values()))) and set(YM)=={j for j in range(n-1) if ty in('S','T') or j!=ty-1},"weights")
        for j in YM:
            nT=len(W); RL=tr_(YM[j]); need(all(sum(RL[t][a]*W[t]*RL[t][b] for t in range(nT) if RL[t][a] and RL[t][b])==(W[a] if a==b else 0) for a in range(nT) for b in range(nT)),"weights invariant"); RLi,ll=iscale(RL)
            for nu,B in pt:
                need(B.shape[0]==nT and B.shape[-2]==dim[nu] and B.ndim==(4 if ty=='S' else 3) and (ty!='S' or B.shape[1]==n),"block tensor"); RA,lA=RN(nu,j); lhs=app(T_sparse(RA,dim[nu]),B,B.ndim-2)*ll; Y=B
                if ty=='S': z=list(range(n)); z[j],z[j+1]=j+1,j; Y=B[:,z]
                cnt+=1; need((lhs==app(RLi,Y,0)*lA).all(),f"intertwining of block {ty} {lab} generator {j}")
        if ty=='S':
            for nu,B in pt: need(not (B.sum(axis=1)!=0).any(),"S(x)1=0")
    log(f"3 OK: {cnt} exact intertwining identities: S equivariant, S1=0, SOS_T and SOS_k invariant")
    if part==['struct']: print(f"VERDICT: steps 1-3 passed for sha256 {sha}",flush=True); sys.exit(0)
# ---------- 4 unisolvent points
p_=2147483629; assert all(p_%q for q in range(2,46342)); rm=[np.array([[v.numerator*pow(v.denominator,-1,p_)%p_ for v in r] for r in M],dtype=np.int64) for M in rho]; hm=np.array([v.numerator*pow(v.denominator,-1,p_)%p_ for v in h],dtype=np.int64); rng=np.random.default_rng(20261227)
def mmod(A,B): lo,hi_=B&0xffff,B>>16; return ((A@hi_%p_<<16)+A@lo)%p_       # exact: p<2^31, inner size 14
def group(comp):
    g=[];o=0
    for b in comp: g+=range(o,o+b-1); o+=b
    seen={tuple(range(n)):np.eye(D,dtype=np.int64)}; todo=[tuple(range(n))]
    while todo:
        q=todo.pop()
        for j in g:
            r=q[:j]+(q[j+1],q[j])+q[j+2:]
            if r not in seen: seen[r]=mmod(seen[q],rm[j]); todo.append(r)
    assert len(seen)==math.prod(math.factorial(b) for b in comp); return list(seen.values())
dims={t:molien(la,(n,) if t=='T' else (t,n-t),6) for t in tags}; log("4 invariant dimensions in degree 6 (Molien):",dims)
def rank_of(tag,X):
    full=tag=='T'; H=group((n-1,1) if full else (tag,n-tag)); cos=[np.eye(D,dtype=np.int64)]
    if full:
        for i in range(n-2,-1,-1): cos.append(mmod(rm[i],cos[-1]))
    K=dims[tag]+8; Lf=rng.integers(0,p_,(D,K)); y0=rng.integers(0,p_,(1,D)); gens=[j for j in range(n-1) if full or j!=tag-1]; Z=np.concatenate([X%p_,y0]+[mmod(y0,rm[j].T) for j in gens]).astype(np.int64); Xm=Z*hm%p_; A=np.zeros((len(Z),K),dtype=np.int64)
    for c in cos:
        Xc=mmod(Xm,c)
        for M in H: V=mmod(Xc,mmod(M,Lf)); W=V*V%p_; A=(A+W*W%p_*W)%p_
    P=len(X); need((A[P:]==A[P]).all(),"Reynolds averages invariant under the generators"); return nmod_mat(P,K,[int(v) for v in A[:P].ravel()],p_).rank()
pts={}
for t in tags:
    P=dims[t]+4; X=np.random.default_rng([7,alltags.index(t)]).integers(-2,3,(P,D)); pts[t]=X
    if sl[0]==0: r=rank_of(t,X); need(r==dims[t],f"unisolvence of {P} points for tag {t}: rank {r}"); log(f"4 OK tag {t}: {P} points, evaluation rank mod {p_} = {r} = dim of invariants => unisolvent")
# ---------- 5 exact evaluation
EF={nu:fm(e.reshape(len(mon),-1)) for nu,e in E.items()}
def feats(mo): M=fm(mo); return {nu:fa(M*e).reshape(len(mo),dim[nu],mult[nu]) for nu,e in EF.items()}
def psi(b,f):
    ty,lab,pt,w,K=b; o=[]
    for nu,B in pt:
        P,ds,a=f[nu].shape; Y=fa(fm(f[nu].transpose(0,2,1).reshape(P*a,ds))*fm(np.moveaxis(B,-2,0).reshape(ds,-1))).reshape((P,a)+B.shape[:-2]+(B.shape[-1],)); Y=np.moveaxis(Y,1,-2); o.append(Y.reshape(Y.shape[:-2]+(-1,)))
    U=np.concatenate(o,axis=-1); return fa(fm(U.reshape(-1,U.shape[-1]))*fm(K)).reshape(U.shape[:-1]+(-1,))
GS={q:fm(GI[q][1]) for q,b in enumerate(blocks) if b[0]=='S'}
for t in tags:
    X=pts[t][sl[0]::sl[1]].astype(object); own=[q for q,b in enumerate(blocks) if b[0]==t]; L=fmpz(1); bad=0
    for q in own: b=fmpz(GI[q][0]); L=L*(b//L.gcd(b))
    gv={}
    for q in own: Lq,g=GI[q]; m=len(g); r=L//fmpz(Lq); gv[q]=fmpz_mat(m*(m+1)//2,1,[fmpz(g[i,j])*r*(1 if i==j else 2) for i in range(m) for j in range(i,m)])
    wl=math.lcm(*[c.numerator for q in own for c in blocks[q][3]]); dg=mask[t][mi].sum(axis=1).astype(object)      # Df[L_k x] : every monomial is an eigenvector
    for a0 in range(0,len(X),40):
        Xc=X[a0:a0+40]; P=len(Xc); mo=Xc[:,mi[:,0]]*Xc[:,mi[:,1]]*Xc[:,mi[:,2]]; f=feats(mo); g_=feats(mo*dg); yL=[F(0)]*P
        for nu,(Lc,Z) in CM.items():
            V=fa(fm(f[nu].reshape(-1,mult[nu]))*fm(Z)).reshape(f[nu].shape); v=(V*g_[nu]).sum(axis=2)
            for p in range(P): yL[p]+=sum(F(int(c))/w for c,w in zip(v[p],wn[nu]))/Lc
        sv=[F(0)]*P
        for q in GS:
            U=psi(blocks[q],f); w=blocks[q][3]; m=U.shape[-1]; Z=U if t=='T' else np.concatenate([U[:,:,:t],U[:,:,:t].sum(axis=2)[:,:,None]],axis=2); V=fa(fm(Z.reshape(-1,m))*GS[q]).reshape(Z.shape); qd=(V*Z).sum(axis=3); v=qd.sum(axis=2) if t=='T' else qd[:,:,:t].sum(axis=2)*t-qd[:,:,t]; d=GI[q][0]*(1 if t=='T' else t)      # tr(S(1-P_[k])) = sum_{i<k} S_ii-(1/k) sum_{i,j<k} S_ij
            for p in range(P): sv[p]+=sum(F(int(c))/e for c,e in zip(v[p],w))/d
        lhs=[a-b for a,b in zip(sv,yL)] if t=='T' else [b-a for a,b in zip(sv,yL)]; tot=fmpz_mat(P,1)
        for q in own:
            U=psi(blocks[q],f); W=np.array([wl//c.numerator*c.denominator for c in blocks[q][3]],dtype=object)[:,None]; m=U.shape[-1]; ix=[i*m+j for i in range(m) for j in range(i,m)]; ent=[]
            for p in range(P): e=(fm(U[p]*W).transpose()*fm(U[p])).entries(); ent+=[e[z] for z in ix]
            tot+=fmpz_mat(P,len(ix),ent)*gv[q]
        for p in range(P): bad+=fmpz(lhs[p].numerator)*L*wl!=tot[p,0]*fmpz(lhs[p].denominator)
        if bad: break
    log(f"5 tag {t}: nonzero residuals {bad} of {len(X)} points (of {len(pts[t])}); bits of the Gram denominator {int(L).bit_length()}"); need(not bad,f"identity {t}: {bad} nonzero residuals")
if part is None and sl==(0,1): print(f"VERDICT: DETERMINISTICALLY VERIFIED degree-6 certificate: gap_{la}(w) >= gap_RW(w) for all w>=0 on the subsets of [8]; sha256 {sha}",flush=True)
else: print(f"VERDICT: identities {tags} passed (steps 1,4,5; slice {sl[0]}/{sl[1]}) for sha256 {sha}",flush=True)
