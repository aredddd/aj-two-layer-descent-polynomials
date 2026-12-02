"""Certification for larger shapes using a direct (t,u,w) DP (no 7-type refinement). Usage: python3 certify3.py m,n ..."""
import sys
sys.setrecursionlimit(100000)
from functools import lru_cache
from math import comb,factorial
from fractions import Fraction as F
import certify2, certify as C
def H3(m,n):
    fx=(1<<m)-1; fy=(1<<n)-1; d=m+n-1
    @lru_cache(None)
    def rec(ux,uy,lay,lab):
        if ux==fx and uy==fy: return {(0,0):1}     # (des,bad)
        res={}
        for i in range(m):
            if not ux>>i&1:
                dd=1 if (lay==1 or (lay==0 and i<lab)) else 0
                for (a,b),c in rec(ux|1<<i,uy,0,i).items():
                    k=(a+dd,b); res[k]=res.get(k,0)+c
        for j in range(n):
            if not uy>>j&1 and (j>=m or ux>>j&1):
                dd=1 if (lay==1 and j<lab) else 0
                g=1 if (lay==0 and j<lab) else 0
                for (a,b),c in rec(ux,uy|1<<j,1,j).items():
                    k=(a+dd,b+g); res[k]=res.get(k,0)+c
        return res
    r=rec(0,0,-1,-1)
    return {(a,d-a-b,b):c for (a,b),c in r.items()}
def Qfast(m,n):
    out={}
    for (i,j,l),c in H3(m,n).items():
        for a in range(i+1):
            for b in range(j+1):
                k=(i-a,j-b,a+b+l+1); out[k]=out.get(k,0)+F(c*comb(i,a)*comb(j,b),factorial(a+b+l+1))
    return out
if __name__=="__main__":
    from qtest import Q
    assert Qfast(3,3)==Q(3,3) and Qfast(3,4)==Q(3,4) and Qfast(4,3)==Q(4,3)
    C.sturm=certify2.sturm_checked; C.sqfree=lambda p: C.prim(p); C.Q=Qfast
    for a in sys.argv[1:]:
        m,n=map(int,a.split(',')); C.certify(m,n)
