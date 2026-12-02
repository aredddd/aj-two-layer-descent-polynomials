from lib import *
from math import comb,factorial
from ref_lib import interpolate
def gb(a,b):
    r=Fr(1)
    for x in range(b): r*=Fr(a-x,x+1)
    return r
def pkt(n,P=None,d=None):
    """F(r,t) = (1-r)^{d+1} sum_k r^k p(k,t), d=deg_r. returns dict {(i,j)}: coefficient of k^i t^j (Fractions)"""
    P=P or gen.F(n,n); d=d if d is not None else max(i for i,j in P)
    J=max(j for i,j in P); out={}
    for j in range(J+1):
        f=[P.get((i,j),0) for i in range(d+1)]
        vals=[sum(f[i]*gb(k-i+d,d) for i in range(d+1)) for k in range(d+1)]
        pol=interpolate([Fr(i) for i in range(d+1)],vals)
        for i,c in enumerate(pol):
            if c: out[(i,j)]=c
    return out
if __name__=="__main__":
    import random
    rng=random.Random(3)
    for n in range(2,10):
        p=pkt(n)
        assert all(c>0 for c in p.values())
        bad_k=bad_k01=bad_t=0
        for _ in range(40):
            t=Fr(rng.randint(1,400),rng.randint(1,40))
            pk=[sum(c*t**j for (i,j),c in p.items() if i==ii) for ii in range(n)]
            if not real_rooted(pk): bad_k+=1
            else:
                # roots in [-1,0]: p(k) real rooted, check p(-1-s) has no positive roots: coefficients of p(-1-s) all same sign
                q=line_restrict({(i,):c for i,c in enumerate(pk)},[Fr(-1)],[Fr(-1)])
                if not (all(c>=0 for c in q) or all(c<=0 for c in q)): bad_k01+=1
            k=Fr(rng.randint(0,400),rng.randint(1,40))
            pt=[sum(c*k**i for (i,j),c in p.items() if j==jj) for jj in range(n)]
            if not real_rooted(pt): bad_t+=1
        f=len(stable_fails(p,150,rng)) if n<=8 else -1
        print("n=%d p_n(k,t): nonneg coeffs; fails/40: realroot-in-k %d, k-roots in [-1,0] %d, realroot-in-t %d ; (k,t)-stability fails/150: %d"%(n,bad_k,bad_k01,bad_t,f),flush=True)
