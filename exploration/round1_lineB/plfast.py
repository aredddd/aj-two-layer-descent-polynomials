"""Integer-arithmetic versions of gcd / squarefree / Sturm (primitive pseudo-remainder sequences); monkey-patches pl."""
from fractions import Fraction as F
from math import gcd
import pl
def prim(a):
    """rational poly -> primitive integer poly (positive scaling only)"""
    a=pl.trim(list(a))
    den=1
    for c in a:
        c=F(c); den=den*c.denominator//gcd(den,c.denominator)
    b=[int(F(c)*den) for c in a]
    g=0
    for c in b: g=gcd(g,abs(c))
    return [c//g for c in b] if g>1 else b
def prem_pos(a,b):
    """remainder of (positive multiple of a) by b, integer polys"""
    a=list(a); lb=b[-1]; db=len(b)-1
    while len(a)-1>=db and any(a):
        la=a[-1]; s=len(a)-1-db
        m=abs(lb)                      # multiply a by |lb| (positive), subtract sign(lb)*la * x^s * b
        a=[c*m for c in a]
        k=la if lb>0 else -la
        for i in range(db+1): a[i+s]-=k*b[i]
        a.pop()
        while len(a)>1 and a[-1]==0: a.pop()
        if len(a)-1<db: break
        g=0
        for c in a: g=gcd(g,abs(c))
        if g>1: a=[c//g for c in a]
    return a if a else [0]
def pgcd(a,b):
    a=prim(a) if any(a) else [0]; b=prim(b) if any(b) else [0]
    while any(b):
        r=prem_pos(a,b); a,b=b,(prim(r) if any(r) else [0])
    a=[F(c,a[-1]) for c in a]
    return a
def sturm(p):
    p=prim(p); seq=[p,prim(pl.pder(p)) if len(p)>1 else [0]]
    while len(seq[-1])>1:
        r=prem_pos(seq[-2],seq[-1])
        if not any(r): break
        seq.append(prim([-c for c in r]))
    return seq
pl.pgcd=pgcd; pl.sturm=sturm
