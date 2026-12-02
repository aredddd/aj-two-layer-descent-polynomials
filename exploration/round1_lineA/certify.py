"""Rigorous certificate that r -> R_{m,n}(s,1,r) (R = Q/r, degree d=m+n-1 in r, constant positive leading coeff)
is real-rooted for EVERY real s.  Method: Disc_r(s) (exact, by evaluation+interpolation, deg <= d(d-1));
isolate its real roots by Sturm; real-rootedness in r is constant on each complementary open interval
(degree constant, no root collisions) -> test one rational sample per interval exactly; closed by continuity."""
from cand import *
from qtest import Q
from math import gcd
from functools import reduce
import sys,time
def prim(p):
    """scale rational poly by positive rational to primitive integer poly"""
    p=trim(p)
    if not any(p): return [0]
    den=reduce(lambda x,y:x*y//gcd(x,y),[F(c).denominator for c in p],1)
    q=[int(F(c)*den) for c in p]; g=reduce(gcd,[abs(x) for x in q])
    return [x//g for x in q]
def ipmod(a,b):
    """pseudo-remainder-free: exact rational remainder then return as Fractions"""
    a=[F(x) for x in a]
    while len(a)>=len(b) and any(a):
        c=a[-1]/b[-1]; dd=len(a)-len(b)
        for i in range(len(b)): a[i+dd]-=c*b[i]
        a.pop()
        while len(a)>1 and a[-1]==0: a.pop()
    return a if a else [F(0)]
def der(p): return [i*p[i] for i in range(1,len(p))] or [0]
def resultant_disc(p):
    """discriminant up to the standard normalisation: Res(p,p') computed by Euclid over Q (exact)."""
    a=[F(x) for x in p]; b=[F(x) for x in der(p)]
    res=F(1)
    while len(b)>1:
        r=ipmod(a,b); da,db=len(a)-1,len(b)-1
        if not any(r): return F(0)
        dr=len(r)-1
        res*=F((-1)**(da*db))*b[-1]**(da-dr)
        a,b=b,r
    return res*b[0]**(len(a)-1)
def interp(xs,ys):
    n=len(xs); coef=[F(y) for y in ys]
    for j in range(1,n):
        for i in range(n-1,j-1,-1):
            coef[i]=(coef[i]-coef[i-1])/(xs[i]-xs[i-j])
    poly=[F(0)]
    for i in range(n-1,-1,-1):
        new=[F(0)]*(len(poly)+1)
        for k,c in enumerate(poly): new[k+1]+=c; new[k]-=c*xs[i]
        new[0]+=coef[i]; poly=new
    return trim(poly)
def ev(p,x):
    v=0
    for c in reversed(p): v=v*x+c
    return v
def sturm(p):
    p=prim(p); seq=[p,prim(der(p))]
    while len(seq[-1])>1:
        r=ipmod(seq[-2],seq[-1])
        if not any(r): break
        seq.append(prim([-x for x in r]))
    return seq
def nvar(seq,x):
    s=[v for v in (ev(q,x) for q in seq) if v]
    return sum(1 for u,v in zip(s,s[1:]) if (u>0)!=(v>0))
def sqfree(p):
    a=[F(x) for x in p]; b=[F(x) for x in der(p)]
    while any(b): a,b=b,ipmod(a,b)
    g=a
    if len(g)==1: return prim(p)
    q=[F(0)]*(len(p)-len(g)+1); r=[F(x) for x in p]
    while len(r)>=len(g) and any(r):
        c=r[-1]/g[-1]; dd=len(r)-len(g); q[dd]=c
        for i in range(len(g)): r[i+dd]-=c*g[i]
        r.pop()
    return prim(q)
def certify(m,n,verbose=True):
    t0=time.time(); d=m+n-1
    q=Q(m,n)
    def slice_poly(s):   # R(s,1,r) coefficients in r
        out=[F(0)]*(d+1)
        for (i,j,k),c in q.items(): out[k-1]+=c*F(s)**i
        return out
    deg=d*(d-1)
    xs=[F(x) for x in range(-(deg//2),deg-deg//2+1)]
    ys=[resultant_disc(slice_poly(x)) for x in xs]
    disc=interp(xs,ys)
    assert any(disc), "discriminant identically zero"
    # extra consistency check at a point not used
    assert ev(disc,F(977,13))==resultant_disc(slice_poly(F(977,13)))
    ds=sqfree(disc); seq=sturm(ds)
    B=1+max([abs(F(c,ds[-1])) for c in ds[:-1]]+[F(0)])   # Cauchy bound
    B=F(int(B)+1)
    nroots=nvar(seq,-B)-nvar(seq,B)
    # isolate
    ivs=[]
    stack=[(-B,B,nroots)]
    while stack:
        lo,hi,k=stack.pop()
        if k==0: continue
        if k==1: ivs.append((lo,hi)); continue
        mid=(lo+hi)/2
        while ev(ds,mid)==0: mid=(lo+mid)/2+F(1,7)*(hi-lo)/64
        kl=nvar(seq,lo)-nvar(seq,mid)
        stack.append((lo,mid,kl)); stack.append((mid,hi,k-kl))
    ivs.sort()
    samples=[-B]+[hi for lo,hi in ivs]
    assert all(ev(ds,x)!=0 for x in samples)
    ok=True
    for x in samples:
        r,nn=count_real_roots(slice_poly(x))
        if r!=nn or nn!=d: ok=False; print("  NOT real-rooted (or not simple) at s=",x,r,nn)
    if verbose: print((m,n),"d=%d deg Disc=%d, distinct real roots of Disc: %d, samples tested: %d, certified=%s, %.1fs"%(d,len(disc)-1,nroots,len(samples),ok,time.time()-t0)); sys.stdout.flush()
    return ok
if __name__=="__main__":
    for a in sys.argv[1:]:
        m,n=map(int,a.split(',')); certify(m,n)
