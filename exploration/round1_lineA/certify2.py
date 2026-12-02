"""Same certificate as certify.py but the Sturm chain of Disc(s) uses integer pseudo-remainders (primitive parts,
signs tracked), which is much faster.  Usage: python3 certify2.py m,n ..."""
from certify import *
from math import gcd
from functools import reduce
def iprim(q):
    g=reduce(gcd,[abs(x) for x in q]) or 1
    return [x//g for x in q]
def neg_prem_signed(a,b):
    """returns positive multiple of -(a mod b), integer primitive"""
    a=list(a); lb=b[-1]; db=len(b)-1; sgn=1
    while len(a)-1>=db and any(a):
        la=a[-1]; dd=len(a)-1-db
        # a <- lb*a - la*x^dd*b ; multiplying by lb flips sign if lb<0
        a=[lb*x for x in a]
        if lb<0: sgn=-sgn
        for i in range(db+1): a[i+dd]-=la*b[i]
        a.pop()
        while len(a)>1 and a[-1]==0: a.pop()
        a=iprim(a)
    if not any(a): return None
    return iprim([-sgn*x for x in a])
def sturm_int(p):
    seq=[iprim(p),iprim(der(p))]
    while len(seq[-1])>1:
        r=neg_prem_signed(seq[-2],seq[-1])
        if r is None: break
        seq.append(r)
    return seq
import certify as C
def sturm_checked(p):
    s=sturm_int(prim(p))
    return s
if __name__=="__main__":
    # cross-check the integer chain against the rational chain on a small case, then run
    import random
    rng=random.Random(1)
    for _ in range(30):
        p=[rng.randint(-9,9) for _ in range(9)]+[rng.randint(1,5)]
        p=sqfree(p)
        s1=C.sturm(p); s2=sturm_int(prim(p))
        assert s1==s2,(s1,s2)
    C.sturm=sturm_checked
    C.sqfree=lambda p: prim(p)   # Sturm chain of (p,p') counts distinct real roots also for non-squarefree p (endpoints non-roots)
    for a in sys.argv[1:]:
        m,n=map(int,a.split(',')); C.certify(m,n)
