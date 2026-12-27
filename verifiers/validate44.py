"""Independent exact validation of the model data in the (4,4) certificate.  Python standard library only (Fractions), nothing imported from the other checkers.
 a) L_A on V for all sets A: number of distinct L_A per size => order of the stabilizer of L_[k] in S_8 (orbit-stabilizer); fixed-space dimensions
 b) Molien dimensions, also the published degree-8 numbers 31, 244, 358, 523 of the old certificate as a cross-check of the code
 c) dimension count of all isotypic blocks before facial reduction: sum dim*mult = 560 (T,2,4) and 7*560 (S)
 d) all Gram matrices and symmetric parts of the multiplier matrices positive definite by rational LDL^T
 e) further reductions of size 4: L_A=L_{A^c} on V; joint spectrum that excludes a linear replacement of L_[4] by smaller sets
usage: validate44.py cert.json.gz"""
import sys,gzip,json,math,itertools,time
from fractions import Fraction as F
t0=time.time(); J=json.load(gzip.open(sys.argv[1],'rt')); n=8; rho=[[[F(v) for v in r] for r in M] for M in J['rho']]; D=len(rho[0]); R=range(D); I=[[F(int(i==j)) for j in R] for i in R]
def say(*a): print(f"[{time.time()-t0:5.1f}s]",*a,flush=True)
def need(c,m):
    if not c: print("VALIDATION FAILED:",m,flush=True); sys.exit(1)
def mul(A,B): S=[[(j,v) for j,v in enumerate(r) if v] for r in B]; O=[]; [O.append(row(a,S)) for a in A]; return O
def row(a,S):
    o=[F(0)]*D
    for k,x in enumerate(a):
        if x:
            for j,v in S[k]: o[j]+=x*v
    return o
add=lambda *M:[[sum(x) for x in zip(*r)] for r in zip(*M)]; sc=lambda c,M:[[c*x for x in r] for r in M]; fz=lambda M:tuple(map(tuple,M))
def transp(i,j):          # (i j), i<j
    M=rho[j-1]
    for l in range(j-2,i-1,-1): M=mul(mul(rho[l],M),rho[l])
    return M
P={}
for k in range(2,n+1):
    M=I
    for q in range(2,k+1): M=mul(M,sc(F(1,q),add(I,*[transp(i,q-1) for i in range(q-1)])))
    A0=tuple(range(k)); P[A0]=M; todo=[A0]
    while todo:
        A=todo.pop()
        for j in range(n-1):
            B=tuple(sorted({j:j+1,j+1:j}.get(a,a) for a in A))
            if B not in P: P[B]=mul(mul(rho[j],P[A]),rho[j]); todo.append(B)
need(len(P)==2**n-n-1,"number of sets"); info={}
for k in range(2,n+1): S=[A for A in P if len(A)==k]; info[k]=(sum(P[S[0]][i][i] for i in R),len(S),len({fz(P[A]) for A in S}))
say("a) size: (dim fixed space, number of sets, distinct operators)",{k:(int(a),b,c) for k,(a,b,c) in info.items()}); need([int(info[k][0]) for k in range(2,9)]==[9,4,1,0,0,0,0] and [info[k][2] for k in (2,3,4)]==[28,56,35],"stabilizers")
say("a) stabilizer orders of L_[k] on V: k=2:",40320//28,"= 2!6!;  k=3:",40320//56,"= 3!5!;  k=4:",40320//35,"= 2*4!4! (S_4 wr S_2); the identity for k=4 uses the subgroup S_4 x S_4, which also fixes L_[4] on R^8")
def parts(m,b=None):
    if m==0: yield (); return
    for k in range(min(m,b or m),0,-1):
        for r in parts(m-k,k): yield (k,)+r
def perm_of(ct):
    g=[]; p=0
    for c in ct: g+=list(range(p,p+c-1)); p+=c
    return g
chi={}
for ct in parts(n):
    M=I
    for j in perm_of(ct): M=mul(M,rho[j])
    chi[ct]=sum(M[i][i] for i in R)         # character computed from the matrices themselves
z=lambda ct:math.prod(k**ct.count(k)*math.factorial(ct.count(k)) for k in set(ct)); pw=lambda ct,j:tuple(sorted([c//math.gcd(c,j) for c in ct for _ in range(math.gcd(c,j))],reverse=True))
def molien(comp,d):
    tot=F(0)
    for cs in itertools.product(*[list(parts(b)) for b in comp]):
        ct=tuple(sorted(sum(cs,()),reverse=True)); h=[F(1)]
        for r in range(1,d+1): h.append(sum(chi[pw(ct,i)]*h[r-i] for i in range(1,r+1))/r)
        tot+=h[d]/math.prod(z(c) for c in cs)
    return tot
need(sum(c*c/z(ct) for ct,c in chi.items())==1,"irreducible"); m6=[molien(c,6) for c in ((8,),(2,6),(4,4))]; m8=[molien(c,8) for c in ((8,),(2,6),(3,5),(4,4))]; say("b) character norm 1; invariant dimensions degree 6 (T,2,4):",*m6,"; degree 8 (T,2,3,4):",*m8); need(m6==[10,51,101] and m8==[31,244,358,523],"Molien")
hook=lambda la:math.factorial(sum(la))//math.prod(la[i]-j+sum(1 for r in la if r>j)-i-1 for i in range(len(la)) for j in range(la[i])) if la else 1
cnt={}
for b in J['blocks']: cnt[b['tag']]=cnt.get(b['tag'],0)+math.prod(hook(l) for l in b['label'])*len(b['K']); need(len(b['w'])==math.prod(hook(l) for l in b['label']),"block dimension")
cov=sum(hook(tuple(map(int,k.split(','))))*v['E']['shape'][2] for k,v in J['covariants'].items()); say("c) covariants",cov,"; sum dim*mult over the listed blocks",cnt,"(a deficit means isotypic parts removed entirely by facial reduction)"); need(cov==560 and all(v<=(3920 if t=='S' else 560) for t,v in cnt.items()),"dimension count")
def ldl(G):
    G=[r[:] for r in G]; m=len(G)
    for k in range(m):
        if G[k][k]<=0: return False
        for i in range(k+1,m):
            c=G[i][k]/G[k][k]
            for j in range(k+1,m): G[i][j]-=c*G[k][j]
    return True
hx=lambda s:int(s,16)
for b in J['blocks']: g=b['G']; m=len(g); need(hx(b['den'])>0 and all(F(v)>0 for v in b['w']) and ldl([[F(hx(g[max(i,j)][min(i,j)])) for j in range(m)] for i in range(m)]),"Gram block "+b['tag'])
for k,v in J['multiplier'].items(): C=[[F(hx(x)) for x in r] for r in v['C']]; need(hx(v['den'])>0 and ldl([[C[i][j]+C[j][i] for j in range(len(C))] for i in range(len(C))]),"multiplier "+k)
say("d)",len(J['blocks']),"Gram blocks and",len(J['multiplier']),"multiplier matrices positive definite by rational LDL")
A=(0,1,2,3); Ac=(4,5,6,7); need(P[A]==P[Ac],"complement"); L=lambda B:add(I,sc(F(-1),P[B])); Q1=add(*[L(B) for B in itertools.combinations(A,2)]); Q2=add(*[L(B) for B in itertools.combinations(Ac,2)]); need(Q1==Q2,"pair sums"); X=I
def shift(M,c): return add(M,sc(F(-c),I))
E3=mul(Q1,shift(Q1,2)); need(not any(v for r in mul(E3,shift(Q1,3)) for v in r),"spectrum 0,2,3"); r3=sum(E3[i][i] for i in R)/3; tr=sum(Q1[i][i] for i in R); r2=(tr-3*r3)/2; need(mul(L(A),Q1)==Q1 and r3==4 and r2==9,"spectrum")
say(f"e) L_A=L_(A^c) on V for |A|=4. Sum of the six pair terms in A: eigenvalues 0,2,3 with multiplicities {D-r2-r3},{r2},{r3}, where L_A = 0,1,1")
print("   Linear replacement of L_A, |A|=4, by sum c_B L_B: on V the sum must vanish on the fixed line of A, so B lies in A or in A^c; averaging gives c on pairs in A, d on pairs in A^c, e on A^c.\n   R^8 needs 2c>=1, V needs 3c+3d+e<=1 on the eigenvalue 3: contradiction.  Size 4 needs its own identity.")
print("VALIDATION PASSED",flush=True)
