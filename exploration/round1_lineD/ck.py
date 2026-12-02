"""c_k(sigma,t) = [r^k] Phi_{m,n}(r,sigma,t)/(1-r)^{m+1}; for m>=n: Phi_{m',n} = (1-r)^{m'+1} sum_k k^{m'-m} c_k r^k."""
import random
from math import comb
from cert_theta import Phi
from core import *
rng=random.Random(6)
def ck(m,n,k):
    R={}
    for (a,b,c),v in Phi(m,n).items():
        if k-a>=0:
            w=v*comb(k-a+m,m)
            if w: R[(b,c)]=R.get((b,c),0)+w
    return R
def show(R):
    return " + ".join("%d*s^%d*t^%d"%(v,b,c) for (b,c),v in sorted(R.items()))
# check the k^{m'-m} formula
ok=True
for n in (2,3):
    for mp in (n+1,n+2):
        for k in range(0,6):
            A=ck(mp,n,k); B={key:v*k**(mp-n) for key,v in ck(n,n,k).items() if v*k**(mp-n)}
            ok&=(A==B)
print("c_k(m',n)=k^{m'-n} c_k(n,n):",ok)
for (m,n) in [(2,2),(3,3)]:
    for k in range(0,4): print((m,n),"k=%d"%k,show(ck(m,n,k)))
for (m,n) in [(2,2),(3,3),(4,4),(5,5),(2,3),(3,4),(3,5),(4,6)]:
    res=[]
    for k in range(0,7):
        R=ck(m,n,k)
        res.append(len(stable_test(R,150,rng)) if R and max(b+c for b,c in R)>0 else 0)
    print((m,n),"stability fails of c_k(sigma,t), k=0..6:",res,flush=True)
