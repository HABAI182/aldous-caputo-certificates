"""Small exact helpers shared by the verifiers (Fractions only)."""
from fractions import Fraction as F
def mul(A,B):
    Bs=[[(j,v) for j,v in enumerate(r) if v] for r in B]; O=[]
    for r in A:
        o=[F(0)]*len(B[0])
        for k,a in enumerate(r):
            if a:
                for j,v in Bs[k]: o[j]+=a*v
        O.append(o)
    return O
def mulvec(M,x): return [sum(a*v for a,v in zip(r,x) if a) for r in M]
def MN(la,ct):
    """Murnaghan-Nakayama character via beta numbers"""
    if not ct: return 1
    r=ct[0]; L=len(la); b=[la[i]+L-1-i for i in range(L)]; s=0
    for i in range(L):
        x=b[i]-r
        if x>=0 and x not in b: nb=sorted([x if y==b[i] else y for y in b],reverse=True); sg=(-1)**sum(1 for y in b if x<y<b[i]); s+=sg*MN(tuple(nb[k]-(L-1-k) for k in range(L)),ct[1:])
    return s
def parts(n,m=None):
    m=m or n
    if n==0: yield (); return
    for k in range(min(n,m),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def rep_check(la,rho,h):
    n=sum(la); D=len(h); I=[[F(int(i==j)) for j in range(D)] for i in range(D)]; ok=min(h)>0
    for j in range(n-1):
        ok&=mul(rho[j],rho[j])==I; ok&=all(rho[j][a][b]*h[a]==rho[j][b][a]*h[b] for a in range(D) for b in range(D))
        if j<n-2: ok&=mul(mul(rho[j],rho[j+1]),rho[j])==mul(mul(rho[j+1],rho[j]),rho[j+1])
        for i in range(j+2,n-1): ok&=mul(rho[i],rho[j])==mul(rho[j],rho[i])
    for ct in parts(n):
        M=I; p=0
        for c in ct:
            for j in range(p,p+c-1): M=mul(M,rho[j])
            p+=c
        ok&=sum(M[i][i] for i in range(D))==MN(la,ct)
    return bool(ok)
def coset_projections(rho,sizes):
    D=len(rho[0]); I=[[F(int(i==j)) for j in range(D)] for i in range(D)]; M=I; P={}
    for k in range(2,max(sizes)+1):
        A=[r[:] for r in I]
        for i in range(k-1):
            T=rho[k-2]
            for l in range(k-3,i-1,-1): T=mul(mul(rho[l],T),rho[l])
            A=[[a+b for a,b in zip(x,y)] for x,y in zip(A,T)]
        M=mul(M,[[a/k for a in r] for r in A]); P[k]=M
    return P
