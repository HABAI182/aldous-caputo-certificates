#!/usr/bin/env python3
"""Negative control: the checker must reject altered certificates.  Usage: python3 -I tamper.py cert.json verify.py"""
import json,sys,subprocess,tempfile,os,copy
from fractions import Fraction as Q
C=json.load(open(sys.argv[1]))
def bump(s): return str(Q(s)+Q(1,10**40))
def t(name,f):
    c=copy.deepcopy(C);f(c)
    with tempfile.TemporaryDirectory() as T:
        p=os.path.join(T,'c.json');json.dump(c,open(p,'w'))
        r=subprocess.run([sys.executable,'-I',sys.argv[2],p],capture_output=True,text=True)
    ok=r.returncode!=0 and 'CERTIFICATE VALID' not in r.stdout
    print(('rejected ' if ok else 'ACCEPTED (BUG) ')+name);return ok
def w(k):
    def f(c): c['squares'][k][0][0]=bump(c['squares'][k][0][0])
    return f
def neg(c): c['squares']['T'][0][0]=str(-Q(c['squares']['T'][0][0]))
def yy(c): k=next(iter(c['y'][0]));c['y'][0][k]=bump(c['y'][0][k])
def e(c): c['eta']='0'
def m(c): c['mu']=[3,2]
def g(c): c['gens'][0][0][0]=bump(c['gens'][0][0][0])
R=[t('weight of one %s square changed by 1e-40'%k,w(k)) for k in C['squares']]+[t('one T weight made negative',neg),t('one coefficient of y changed by 1e-40',yy),t('eta = 0',e),t('label mu changed to (3,2)',m),t('one entry of a generator changed by 1e-40',g)]
print('NEGATIVE CONTROLS PASSED' if all(R) else 'FAILED');sys.exit(not all(R))
