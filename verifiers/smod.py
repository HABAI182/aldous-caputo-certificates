"""Exact values of tr S(x) and tr(S(x)(1-P_[k])) at many integer points, multimodular, multithreaded BLAS inside one process.
For every S block:  U_t(x) = [ f_nu(x) contracted with B_t ] Q,   S = sum_t (1/w_t) U_t G U_t^T.
All tensors are integers, so with W=lcm of numerators of the weights and den(G)=L the numbers
      N_T = L W tr S,   N_k = k L W tr(S(1-P_[k])) = sum_t (W/w_t) ( k sum_{i<k} <u_ti,G u_ti> - <s_tk,G s_tk> ),   s_tk = sum_{i<k} u_ti
are integers.  They are computed modulo primes p<2^23.  Every matrix product is a float64 dgemm on residues in [0,p) with inner size < 128, so all
partial sums are integers below 2^53 and the products are exact.  |N| is bounded by the same expression evaluated with absolute values in floating
point (times 2^20, far beyond any rounding effect); primes are used until their product exceeds four times this bound, so CRT returns N itself."""
import math,numpy as np
from fractions import Fraction as F
def primes(k):
    q=2**23-1; o=[]
    while len(o)<k:
        if all(q%r for r in range(3,2900,2)): o.append(q)
        q-=2
    return o
class Lim:
    """integer array stored in 30-bit limbs (top limb signed) for fast reduction; also its absolute values as floats"""
    def __init__(s,A):
        A=np.asarray(A,dtype=object); s.sh=A.shape; v=[int(z) for z in A.ravel()]; L=max((abs(z).bit_length() for z in v),default=1)//30+1; s.l=[np.array([(z>>(30*i))&(2**30-1) if i<L-1 else z>>(30*i) for z in v],dtype=np.int64) for i in range(L)]; s.ab=np.array([abs(float(z)) for z in v]).reshape(s.sh)
        assert all(sum(int(l[i])<<(30*j) for j,l in enumerate(s.l))==v[i] for i in range(0,len(v),max(1,len(v)//50)))
    def mod(s,p):
        r=np.zeros(len(s.l[0]),dtype=np.int64)
        for i,l in enumerate(s.l): r+=(l%p)*pow(2,30*i,p)%p
        return (r%p).astype(np.float64).reshape(s.sh)
class SM:
    def __init__(s,n,sizes,hi,lev,blocks,GS,ex):
        """lev: {nu:(list of (lam,nonzeros (t,s,v,b,c),(T,a)), sel)}, blocks: S blocks (parts,w,Qm), GS: (den, integer Gram matrix)"""
        s.n,s.sizes,s.hi,s.ex=n,sizes,[int(v) for v in hi],ex; D=s.D=len(hi); s.iu=np.triu_indices(D); pos=np.zeros((D,D),dtype=int); pos[s.iu]=np.arange(len(s.iu[0])); pos=np.maximum(pos,pos.T); s.lv={}
        for nu,(Ls,sel) in lev.items():
            cols=[]
            for lam,nz,(T,a) in Ls:
                W=np.zeros((len(s.iu[0]),T,a),dtype=object)
                for t,u,v,b,c in nz: W[pos[u,v],t,b]+=c
                cols.append(W)
            s.lv[nu]=np.concatenate(cols,axis=2)[:,:,sel]
        s.bl=blocks; s.GS=GS; s.W=[math.lcm(*[F(c).numerator for c in w]) for _,w,_ in blocks]; I=lambda A: Lim(A); s.C={'hi':I(np.array(s.hi,dtype=object))}
        for nu,W in s.lv.items(): s.C['lev',nu]=I(W.reshape(len(s.iu[0]),-1))
        for q,(pt,w,Qm) in enumerate(blocks):
            s.C['w',q]=I(np.array([s.W[q]//F(c).numerator*F(c).denominator for c in w],dtype=object)); s.C['Q',q]=I(Qm); s.C['g',q]=I(GS[q][1])
            for z,(nu,B) in enumerate(pt): s.C['B',q,z]=I(np.moveaxis(B,2,0).reshape(B.shape[2],-1))
    def run(s,X,R,red):
        """X: float points (residues or absolute values); R: name -> float array; red: reduction after each product.  -> list of P x (n+#sizes)"""
        n=s.n; P=len(X); x=red(X*R['hi']); mo=red(x[:,s.iu[0]]*x[:,s.iu[1]]); fe={}; out=[]
        for nu,W in s.lv.items():
            M=R['lev',nu]; a=0
            for c in range(0,M.shape[0],120): a=red(a+red(mo[:,c:c+120]@M[c:c+120]))
            fe[nu]=a.reshape((P,)+W.shape[1:])
        for q,(pt,w,Qm) in enumerate(s.bl):
            o=[]
            for z,(nu,B) in enumerate(pt):
                f=fe[nu]; ds,m=f.shape[1:]; T,a=B.shape[0],B.shape[3]; assert ds<=120
                Y=red(f.transpose(0,2,1).reshape(P*m,ds)@R['B',q,z]).reshape(P,m,T,n,a); o.append(Y.transpose(0,2,3,1,4).reshape(P,T,n,m*a))
            U=np.concatenate(o,axis=3); del o; assert max(R['Q',q].shape)<=120 and len(R['g',q])<=120
            U=red(U@R['Q',q]); pre=np.stack([red(U[:,:,:k].sum(2)) for k in s.sizes],axis=2); Z=np.concatenate([U,pre],axis=2); V=red(Z@R['g',q]); d=red(red(V*Z).sum(3)); out.append(red(red(d*R['w',q][None,:,None]).sum(1)))
        return out
    def values(s,X,log=lambda *a:None,chunk=40):
        """-> trS (list of Fractions), {k: list of Fractions}"""
        P=len(X); X=np.array(X).astype(np.int64); sl=[slice(a,min(a+chunk,P)) for a in range(0,P,chunk)]; nb=len(s.bl); R={k:v.ab for k,v in s.C.items()}; bd=list(s.ex.map(lambda c:s.run(np.abs(X[c]).astype(float),R,lambda v:v),sl))
        bits=max(math.log2(max(1.,float(b.sum(1).max())*2*max(s.sizes))) for r in bd for b in r)+22; pr=primes(int(bits/22.99)+1); M=math.prod(pr); assert math.log2(M)>=bits; acc=[np.zeros((P,1+len(s.sizes)),dtype=object) for _ in s.bl]
        for p in pr:
            pf=float(p); R=dict(zip(s.C,s.ex.map(lambda v:v.mod(p),s.C.values()))); c=M//p*pow(M//p,-1,p)
            def go(z):
                r=s.run((X[z]%p).astype(float),R,lambda v:np.mod(v,pf)); return [np.mod(np.stack([d[:,:s.n].sum(1)]+[d[:,:k].sum(1)*k-d[:,s.n+j] for j,k in enumerate(s.sizes)],axis=1),pf).astype(np.int64) for d in r]
            for z,r in zip(sl,s.ex.map(go,sl)):
                for q in range(nb): acc[q][z]+=r[q].astype(object)*c
        t=[F(0)]*P; u={k:[F(0)]*P for k in s.sizes}
        for q in range(nb):
            v=acc[q]%M; v=np.where(v>M//2,v-M,v); dn=int(s.GS[q][0])*s.W[q]
            for i in range(P):
                t[i]+=F(int(v[i,0]),dn)
                for j,k in enumerate(s.sizes): u[k][i]+=F(int(v[i,1+j]),dn*k)
        log(f"   S values at {P} points; {len(pr)} primes, bound 2^{bits:.0f}"); return t,u
