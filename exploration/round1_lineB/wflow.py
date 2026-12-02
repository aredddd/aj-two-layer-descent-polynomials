"""Decoupled first-layer flow.  W_n := F_{n,n}(r,t) (r = xx-descents, t = other descents),  W_{m+1} := ((m+1) r + r(1-r) d/dr) W_m.
Claim: D_{m,n}(t) = W_m(t,t) for all m>=n.  Check against aj.D_poly; test (r,t)-stability of W_m (exact Sturm on random lines)."""
import sys,random
from collections import defaultdict
from fractions import Fraction as F
from aj import D_poly
from biv2 import F2
from t4iii import stable_test
from functools import lru_cache
def Fdiag(n):
    """F_{n,n}(r,t) by DP over (used x mask, used y mask, last letter): dict (a,b)->coef"""
    m=n; full=(1<<n)-1
    @lru_cache(None)
    def rec(ux,uy,lay,lab):
        if ux==full and uy==full: return {(0,0):1}
        res={}
        for i in range(m):
            if not ux>>i&1:
                d=(1,0) if (lay==0 and i<lab) else ((0,1) if lay==1 else (0,0))
                for (a,b),c in rec(ux|1<<i,uy,0,i).items():
                    k=(a+d[0],b+d[1]); res[k]=res.get(k,0)+c
        for j in range(n):
            if not uy>>j&1 and (ux>>j&1):
                if lay==0 and j<lab: continue
                d=(0,1) if (lay==1 and j<lab) else (0,0)
                for (a,b),c in rec(ux,uy|1<<j,1,j).items():
                    k=(a+d[0],b+d[1]); res[k]=res.get(k,0)+c
        return res
    return rec(0,0,-1,-1)
def E(f,c):
    g=defaultdict(int)
    for (a,b),v in f.items():
        g[(a+1,b)]+=c*v
        if a: g[(a,b)]+=a*v; g[(a+1,b)]-=a*v
    return {k:v for k,v in g.items() if v}
def diag(f):
    d=defaultdict(int)
    for (a,b),v in f.items(): d[a+b]+=v
    p=[d.get(i,0) for i in range(max(d)+1)]
    while len(p)>1 and p[-1]==0: p.pop()
    return p
if __name__=="__main__":
    random.seed(2026)
    NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 6; MMAX=int(sys.argv[2]) if len(sys.argv)>2 else 9
    for n in range(1,NMAX+1):
        W=Fdiag(n)
        for m in range(n,MMAX+1):
            if m>n: W=E(W,m)
            ok=(diag(W)==D_poly((m,n))) if m+n<=15 else None
            neg=any(v<0 for v in W.values()); degr=max(a for a,b in W)
            bad=stable_test({k:v for k,v in W.items()},2,trials=200 if n<=4 else 60) if len(W)>1 else None
            print((m,n),'W(t,t)==D:',ok,'deg_r',degr,'<=m-1:',degr<=m-1,'neg coeffs:',neg,'stable(r,t):','pass' if bad is None else 'FAIL %s'%bad); sys.stdout.flush()
