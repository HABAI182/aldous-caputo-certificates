"""Exact verifier for exact3.py certificates.  Python ints/Fractions only (numpy object arrays for bookkeeping), own evaluation code;
the tensors in the file are NOT trusted: any tensors give polynomials, and only the facts checked below are used.
 1 rho_j satisfy the Coxeter relations, preserve the positive form h, and have the full character of mu   => the module is V_mu
 2 every Gram block is positive definite: G/max(diag) is rounded to R (16 digits) and R-(m*1e-15)I has positive leading minors (exact Bareiss);
   every weight is positive      => S(x) is PSD and every slack is >=0
 3 the identities  tr S-N^d=SOS_T,  N^(d-1)<x,(1-P_k)x>-tr(S(1-P_k))=SOS_k (k=2..mu_1)  and  S(gx)=gS(x)g^T  hold exactly at random integer
   points with entries in [-10^6,10^6]; both sides are homogeneous polynomials of degree 2d, so by Schwartz-Zippel a false identity
   passes one point with probability <= 2d/(2*10^6+1).
usage: verify3.py file.pkl [npoints] [corrupt]"""
import sys,pickle,math,random,time,numpy as np
from fractions import Fraction as F
from verify2_core import rep_check,coset_projections,mulvec
class Model: pass
t0=time.time(); C=pickle.load(open(sys.argv[1],'rb')); s=C['model']; Gr=C['gram'];
if isinstance(s,dict): m_=Model(); m_.__dict__.update(s); s=m_
def toint(G):
    if isinstance(G,tuple): return G
    L=math.lcm(*[v.denominator for r in G for v in r]); return L,np.array([[v.numerator*(L//v.denominator) for v in r] for r in G],dtype=object)
GI=[toint(G) for G in Gr]; npt=int(sys.argv[2]) if len(sys.argv)>2 else 5; la,d,h,rho=s.la,s.d,s.h,s.rho; n=sum(la); D=len(h); sizes=list(range(2,la[0]+1))
if len(sys.argv)>3: L,g=GI[-1]; g=g*10**9; g[0,0]+=g[0,0]//10**9; GI[-1]=(L*10**9,g)
assert rep_check(la,rho,h); print(f"1 V={la}: Coxeter relations, positive invariant form, full character: OK  t={time.time()-t0:.1f}s",flush=True)
Pk=coset_projections(rho,sizes); low=None
for (ty,lab,parts,w,Qm),(L,G) in zip(s.blocks,GI):
    m=len(G); assert L>0 and all(c>0 for c in w) and (G==G.T).all(); sc=max(G[i,i] for i in range(m)); assert sc>0; E=10**16
    A=np.array([[int(G[i,j]*E//sc)-(10*m if i==j else 0) for j in range(m)] for i in range(m)],dtype=object); prev=1   # floor error <1 per entry, so shift 10m > m >= norm of the error
    for k in range(m):
        assert A[k,k]>0,f"block {ty} {lab}: not positive definite"
        if k+1<m: A[k+1:,k+1:]=(A[k+1:,k+1:]*A[k,k]-np.outer(A[k+1:,k],A[k,k+1:]))//prev
        prev=A[k,k]
print(f"2 {len(Gr)} Gram blocks (largest {max(len(g) for _,g in GI)}) positive definite, weights positive: OK  t={time.time()-t0:.1f}s",flush=True)
def ev(x,want):
    """x list of ints; S as Fractions, SOS values"""
    p1=[a*b for a,b in zip(s.hi,x)]; f={la:np.array(p1,dtype=object)[:,None]}
    for e in range(2,d+1):
        g={}
        for nu,(L,sel) in s.lev[e].items():
            cols=[]
            for lam,nz,(T,a) in L:
                fl=f[lam]; o=np.zeros((T,fl.shape[1],a),dtype=object)
                for t,s_,v,b,c in nz: o[t,:,b]+=c*p1[v]*fl[s_]
                cols.append(o.reshape(T,-1))
            g[nu]=np.concatenate(cols,axis=1)[:,sel]
        f=g
    S=[[F(0)]*n for _ in range(n)]; out={}; acc={}
    for (ty,lab,parts,w,Qm),(L,g) in zip(s.blocks,GI):
        if ty not in want: continue
        for t,c in enumerate(w):
            if ty=='S':
                U=[]
                for i in range(n): U.append(np.concatenate([sum((np.multiply.outer(f[nu][z],B[t,i,z]) for z in range(B.shape[2])),np.zeros((f[nu].shape[1],B.shape[3]),dtype=object)).ravel() for nu,B in parts]))
                U=np.array(U,dtype=object)@Qm; V=U@g@U.T
                for i in range(n):
                    for j in range(n): S[i][j]+=F(int(V[i,j]),L)/c
            else: u=np.concatenate([sum((np.multiply.outer(f[nu][z],B[t,z]) for z in range(B.shape[1])),np.zeros((f[nu].shape[1],B.shape[2]),dtype=object)).ravel() for nu,B in parts])@Qm; k_=(ty,L,F(c).numerator); acc[k_]=acc.get(k_,0)+int(u@g@u)*F(c).denominator
    for (ty,L,c),v in acc.items(): out.setdefault(ty,{}).setdefault(L,[]).append((v,c))
    return S,out
def same(lhs,terms):
    """lhs == sum over L of (1/L) sum v/c, without gcds of huge integers"""
    if len(terms)==1:
        (L,l),=terms.items(); M=math.lcm(*[c for _,c in l]); return lhs.numerator*L*M==lhs.denominator*sum(v*(M//c) for v,c in l)
    return lhs==sum(F(v,L*c) for L,l in terms.items() for v,c in l)
assert all(F(a)/F(b)==F(s.hi[0])/h[0] for a,b in zip(s.hi,h)); rng=random.Random(20261225); good=True; tags={b[0] for b in s.blocks}
for it in range(npt):
    x=[rng.randint(-10**6,10**6) for _ in range(D)]; S,o=ev(x,tags); N=sum(a*v*v for a,v in zip(h,x)); tr=sum(S[i][i] for i in range(n)); good&=same(tr-N**d,o['T']) and all(sum(r)==0 for r in S)
    for k in sizes: Px=mulvec(Pk[k],x); E=N-sum(a*u*v for a,u,v in zip(h,Px,x)); good&=same(N**(d-1)*E-(sum(S[i][i] for i in range(k))-sum(S[i][j] for i in range(k) for j in range(k))/k),o[k])
    if it==0:
        for g in range(n-1):
            y=mulvec(rho[g],x); L=math.lcm(*[F(v).denominator for v in y]); S2,_=ev([int(v*L) for v in y],{'S'}); z=list(range(n)); z[g],z[g+1]=g+1,g; good&=all(S2[i][j]==S[z[i]][z[j]]*L**(2*d) for i in range(n) for j in range(n))
    print(f"3 point {it}{' (with equivariance)' if it==0 else ''}: {'OK' if good else 'MISMATCH'}  t={time.time()-t0:.1f}s",flush=True)
    if not good: break
print("VERDICT:",f"VALID degree-{2*d} certificate: gap_{la}(w) >= gap_RW(w) for all w>=0 on sizes {sizes}; sizes > {la[0]} are automatic (P_A=0)" if good else "REJECTED")
