#!/usr/bin/env python3
"""Negative controls: altered certificates must be rejected.  Usage: python3 -I tamper.py cert_321.json.gz verify_blocks.py [processes]"""
import json,sys,subprocess,tempfile,os,copy,gzip
from fractions import Fraction as Q
C=json.load(gzip.open(sys.argv[1],'rt'));e=Q(1,10**40);NP=sys.argv[3] if len(sys.argv)>3 else '4'
def blk(c,k): return next(b for b in c['blocks'] if b['kind']==k)
def gr(k):
    def f(c): g=blk(c,k)['gram_lower'];g[-1][-1]=str(Q(g[-1][-1])+e)
    return f
def neg(c): g=blk(c,'H')['gram_lower'];g[-1][-1]=str(-Q(g[-1][-1]))
def cf(c): r=c['y'][-1]['coef'][0];r[0]=str(Q(r[0])+e)
def bas(c): v=blk(c,'S')['basis']['v'][0];k=next(iter(v));v[k]+=1
def eta(c): c['eta']='1/21'
def con(c): c['constant']='2000001/1000000'
def m(c): c['mu']=[3,3]
T=[('one S Gram entry changed by 1e-40',gr('S')),('one H Gram entry changed by 1e-40',gr('H')),('one T Gram entry changed by 1e-40',gr('T')),('one coefficient of y changed by 1e-40',cf),('one H Gram diagonal entry made negative',neg),('one integer of an S basis vector changed by 1',bas),('eta changed to 1/21',eta),('constant raised to 2.000001',con),('label mu changed to (3,3)',m)]
ok=True
for name,f in T:
    c=copy.deepcopy(C);f(c)
    with tempfile.TemporaryDirectory() as D:
        p=os.path.join(D,'c.json');json.dump(c,open(p,'w'));r=subprocess.run([sys.executable,'-I',sys.argv[2],p,NP],capture_output=True,text=True)
    rej=r.returncode!=0 and 'CERTIFICATE VALID' not in r.stdout;ok&=rej;why=[l for l in r.stderr.splitlines() if 'Error' in l][-1:] 
    print(('rejected ' if rej else 'ACCEPTED (BUG) ')+name,why,flush=True)
print('NEGATIVE CONTROLS PASSED' if ok else 'FAILED');sys.exit(not ok)
