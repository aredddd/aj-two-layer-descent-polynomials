"""Faster certificate: same criterion as certify.py, but 'Delta(a) has no real root' is proved by the
Vincent-Collins-Akritas (Descartes rule of signs) method on integer coefficients; if VCA does not finish
within the node budget we fall back to nothing (report INCONCLUSIVE)."""
import sys, time
from math import gcd
from functools import reduce
from fractions import Fraction as Fr
from certify import diag_poly, disc_val, interpolate, ev
from rr import count_real_roots, trim
def to_int(p):
    L=reduce(lambda a,b:a*b//gcd(a,b),[c.denominator for c in p],1)
    q=[int(c*L) for c in p]
    g=reduce(gcd,[abs(c) for c in q]) or 1
    return [c//g for c in q]
def shift1(p):
    p=list(p); n=len(p)
    for i in range(n-1):
        for j in range(n-2,i-1,-1): p[j]+=p[j+1]
    return p
def variations(p):
    s=[c for c in p if c]
    return sum(1 for a,b in zip(s,s[1:]) if (a>0)!=(b>0))
def no_positive_root(p,budget=200000):
    """True if proved that integer poly p has no root in (0,inf); None if budget exceeded; False if a root found/sign change certified"""
    stack=[p]; nodes=0
    while stack:
        q=stack.pop(); nodes+=1
        if nodes>budget: return None
        while q and q[0]==0: return False      # root at 0 of transformed poly = a real root
        v=variations(q)
        if v==0: continue
        if v==1: return False                   # exactly one positive root (Descartes) -> real root exists
        q1=shift1(q)                            # roots in (1,inf)
        if q1[0]==0: return False               # root at 1
        stack.append(q1)
        stack.append(shift1(q[::-1]))           # roots in (0,1): (x+1)^n q(1/(x+1))
    return True
def certify_fast(P,label=""):
    t0=time.time()
    assert all(c>=0 for c in P.values())
    d=max(i+j for i,j in P)
    assert sum(c for (i,j),c in P.items() if i+j==d)>0
    D=d*(d-1)
    xs=[Fr(k) for k in range(-(D//2)-1,D-(D//2)+2)]
    ys=[disc_val(diag_poly(P,x)) for x in xs]
    Delta=interpolate(xs[:D+1],ys[:D+1])
    assert all(ev(Delta,x)==y for x,y in zip(xs[D+1:],ys[D+1:]))
    assert any(Delta)
    t1=time.time()
    ip=to_int(Delta)
    assert ip[0]!=0, "Delta(0)=0"
    pos=no_positive_root(ip)
    neg=no_positive_root([c*(-1)**k for k,c in enumerate(ip)])
    p=trim(diag_poly(P,Fr(0))); r,n=count_real_roots(p)
    ok=(pos is True and neg is True and len(p)-1==d and n==d and r==d)
    print(label,"STABLE (certified)" if ok else "INCONCLUSIVE/FAIL pos=%s neg=%s roots=%s/%s"%(pos,neg,r,d),
          "deg=%d discdeg=%d interp %.1fs total %.1fs"%(d,len(Delta)-1,t1-t0,time.time()-t0),flush=True)
    return ok
if __name__=="__main__":
    from cert_theta import Theta_over_t
    from core import F2
    for n in range(2,int(sys.argv[1])+1):
        certify_fast(Theta_over_t(n,n),label="Theta_{%d,%d}(r,t)/t"%(n,n))
