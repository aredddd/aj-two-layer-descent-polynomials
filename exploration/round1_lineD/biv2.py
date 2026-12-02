"""Two-layer AJ words: F_{m,n}(s,t) = sum over valid words s^{#descents landing on an x} t^{#descents landing on a y}.
DP over (set of used x as bitmask, set of used y, last letter)."""
from functools import lru_cache
from fractions import Fraction as Fr
def F2(m,n):
    """returns dict {(i,j): coeff of s^i t^j}"""
    full=(1<<m)-1, (1<<n)-1
    @lru_cache(None)
    def rec(ux,uy,lay,lab):
        # number polys for completions given used sets and last letter (lay,lab); lay=-1 at start
        if ux==full[0] and uy==full[1]: return {(0,0):1}
        res={}
        for i in range(m):
            if not ux>>i&1:
                d=(1,0) if (lay==1 or (lay==0 and i<lab)) else (0,0)
                for (a,b),c in rec(ux|1<<i,uy,0,i).items():
                    k=(a+d[0],b+d[1]); res[k]=res.get(k,0)+c
        for j in range(n):
            if not uy>>j&1 and (j>=m or ux>>j&1):
                if lay==0 and j<lab: continue
                d=(0,1) if (lay==1 and j<lab) else (0,0)
                for (a,b),c in rec(ux,uy|1<<j,1,j).items():
                    k=(a+d[0],b+d[1]); res[k]=res.get(k,0)+c
        return res
    return rec(0,0,-1,-1)
if __name__=="__main__":
    import sys
    N=int(sys.argv[1])
    for m in range(0,N+1):
        for n in range(0,N+1):
            f=F2(m,n)
            print((m,n),"count",sum(f.values()),dict(sorted(f.items())) if m+n<=6 else "")
