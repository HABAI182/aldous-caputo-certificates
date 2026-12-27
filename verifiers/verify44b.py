"""Second checker, PROBABILISTIC, different code path (numpy arithmetic modulo two primes, no flint, no representation theory, no invariant theory).
Tests the three polynomial identities of the degree-6 certificate at random points of F_p^14.  A nonzero residual polynomial of degree 6 vanishes at a
random point with probability <= 6/p (Schwartz-Zippel).  The projection P_[k] is computed modulo p by averaging rho over Sym([k]) through its cosets.
<y,L x> uses the gradient of the covariants and the matrix L_[k]=1-P_[k] itself.   usage: verify44b.py cert.json.gz [npoints]"""
import sys,gzip,json,math,time,hashlib,numpy as np
t0=time.time(); raw=open(sys.argv[1],'rb').read(); print('sha256',hashlib.sha256(raw).hexdigest(),flush=True); J=json.loads(gzip.decompress(raw)); P=int(sys.argv[2]) if len(sys.argv)>2 else 12; total=0
for p in (2147483587,2147483579):
    fr=lambda s:(lambda a,b:a%p*pow(b,-1,p)%p)(*map(int,s.split('/'))); hx=lambda s:int(s,16)%p
    def mm(A,B): return ((A@(B>>16)%p<<16)+A@(B&0xffff))%p          # inner size < 2^15
    def big(A,B):                                                    # split long inner products
        return sum(mm(A[:,a:a+4096],B[a:a+4096]) for a in range(0,B.shape[0],4096))%p
    def dense(A): Z=np.zeros(math.prod(A['shape']),dtype=np.int64); Z[A['ix']]=[hx(v) for v in A['v']]; return Z.reshape(A['shape'])
    rng=np.random.default_rng(p); rho=[np.array([[fr(v) for v in r] for r in M],dtype=np.int64) for M in J['rho']]; D=len(rho[0]); n=len(rho)+1; assert n==8 and D==14 and J['shape']==[4,4] and J['sizes']==[2,4] and {b['tag'] for b in J['blocks']}=={'S','T','2','4'}; mon=np.array(J['monomials']); X=rng.integers(0,p,(P,D)); a,b,c=mon.T; I=np.eye(D,dtype=np.int64)
    m3=lambda u,v,w:u[:,a]*v[:,b]%p*w[:,c]%p; mo=m3(X,X,X); E={k:dense(v['E']) for k,v in J['covariants'].items()}; f={k:big(mo,e.reshape(len(mon),-1)).reshape(P,e.shape[1],e.shape[2]) for k,e in E.items()}
    def yL(Z):
        """<y(x),z> for rows z of Z"""
        g=(m3(Z,X,X)+m3(X,Z,X)+m3(X,X,Z))%p; o=np.zeros(P,dtype=np.int64)
        for k,e in E.items():
            G=big(g,e.reshape(len(mon),-1)).reshape(P,e.shape[1],e.shape[2]); M=J['multiplier'][k]; d=pow(hx(M['den']),-1,p); C=np.array([[hx(v) for v in r] for r in M['C']],dtype=np.int64); w=np.array([pow(fr(v),-1,p) for v in J['covariants'][k]['w']],dtype=np.int64)
            V=mm(f[k].reshape(-1,len(C)),C).reshape(f[k].shape); o=(o+(((V*G%p).sum(2)%p)*w%p).sum(1)%p*d)%p
        return o
    S=np.zeros((P,n,n),dtype=np.int64); sos={}
    for B in J['blocks']:
        o=[]
        for q in B['parts']: T=dense(q['B']); T=np.moveaxis(T,-2,0); F=f[q['nu']]; Y=mm(F.transpose(0,2,1).reshape(-1,F.shape[1]),T.reshape(T.shape[0],-1)).reshape((P,F.shape[2])+T.shape[1:]); Y=np.moveaxis(Y,1,-2); o.append(Y.reshape(Y.shape[:-2]+(-1,)))
        U=np.concatenate(o,-1); K=np.array([[hx(v) for v in r] for r in B['K']],dtype=np.int64); U=mm(U.reshape(-1,len(K)),K).reshape(U.shape[:-1]+(-1,)); m=U.shape[-1]; G=np.zeros((m,m),dtype=np.int64); w=[pow(fr(v),-1,p) for v in B['w']]; d=pow(hx(B['den']),-1,p)
        for i,r in enumerate(B['G']): G[i,:i+1]=[hx(v) for v in r]; G[:i+1,i]=G[i,:i+1]
        V=mm(U.reshape(-1,m),G).reshape(U.shape)
        for t,wt in enumerate(w):
            if B['tag']=='S':
                for i in range(n):
                    for j in range(n): S[:,i,j]=(S[:,i,j]+((V[:,t,i]*U[:,t,j]%p).sum(1)%p)*(wt*d%p))%p
            else: sos[B['tag']]=(sos.get(B['tag'],0)+((V[:,t]*U[:,t]%p).sum(1)%p)*(wt*d%p))%p
    tr=np.trace(S,axis1=1,axis2=2)%p; r=(tr-yL(X)-sos['T'])%p; bad=int((r!=0).sum()); row=int((S.sum(2)%p!=0).sum()); print(f"[{time.time()-t0:5.1f}s] p={p}: S1=0 failures {row}; identity T nonzero residuals {bad} of {P}",flush=True); total+=bad+row; Pk=I
    for k in range(2,n):
        A=I.copy()
        for i in range(k-1):
            T=rho[k-2]
            for l in range(k-3,i-1,-1): T=mm(mm(rho[l],T),rho[l])
            A=(A+T)%p
        Pk=mm(Pk,A)*pow(k,-1,p)%p
        if str(k) not in sos: continue
        Z=(X-mm(X,Pk.T))%p; tl=(np.trace(S[:,:k,:k],axis1=1,axis2=2)-S[:,:k,:k].sum((1,2))%p*pow(k,-1,p))%p; r=(yL(Z)-tl-sos[str(k)])%p; bad=int((r!=0).sum()); total+=bad; print(f"[{time.time()-t0:5.1f}s] p={p}: identity {k} nonzero residuals {bad} of {P}",flush=True)
print("SECOND CHECK",'PASSED' if total==0 else 'FAILED',flush=True)
