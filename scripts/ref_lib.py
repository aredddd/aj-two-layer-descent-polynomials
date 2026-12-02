"""Referee library (written from scratch): DP enumerators, exact Sturm, discriminant certificates."""
from fractions import Fraction as Fr
from math import gcd, comb, factorial
from functools import reduce
import time
# ---------------- DP over (used-x mask, used-y mask, last letter) ----------------
def dp(m,n,mode):
    """mode 'valid': valid words -> dict (xx-descents, other descents, last_is_y)->count
       mode 'H'    : all chain words -> dict (des, bad)->count"""
    k=min(m,n)
    cur={(0,0,-1):{(0,0):1}}
    for step in range(m+n):
        nxt={}
        for (ux,uy,last),poly in cur.items():
            lastx = 0<=last<m
            lasty = last>=m
            for i in range(m):
                if ux>>i&1: continue
                if mode=='valid': d=(1,0) if (lastx and i<last) else ((0,1) if lasty else (0,0))
                else: d=(1,0) if (lasty or (lastx and i<last)) else (0,0)
                tgt=nxt.setdefault((ux|1<<i,uy,i),{})
                for (a,b),c in poly.items():
                    kk=(a+d[0],b+d[1]); tgt[kk]=tgt.get(kk,0)+c
            for j in range(n):
                if uy>>j&1: continue
                if j<k and not ux>>j&1: continue
                isbad = lastx and j<last
                if mode=='valid':
                    if isbad: continue
                    d=(0,1) if (lasty and j<last-m) else (0,0)
                else:
                    d=(0,1) if isbad else ((1,0) if (lasty and j<last-m) else (0,0))
                tgt=nxt.setdefault((ux,uy|1<<j,m+j),{})
                for (a,b),c in poly.items():
                    kk=(a+d[0],b+d[1]); tgt[kk]=tgt.get(kk,0)+c
        cur=nxt
    out={}
    for (ux,uy,last),poly in cur.items():
        for (a,b),c in poly.items():
            kk=(a,b,int(last>=m)) if mode=='valid' else (a,b)
            out[kk]=out.get(kk,0)+c
    return out
def D_poly(m,n):
    v=dp(m,n,'valid'); c={}
    for (a,b,l),x in v.items(): c[a+b]=c.get(a+b,0)+x
    return [c.get(i,0) for i in range(max(c)+1)]
def F_rt(m,n):
    v=dp(m,n,'valid'); c={}
    for (a,b,l),x in v.items(): c[(a,b)]=c.get((a,b),0)+x
    return c
def H_tuw(m,n):
    return {(a,m+n-1-a-b,b):c for (a,b),c in dp(m,n,'H').items()}
def Q_from_H(Hd):
    out={}
    for (i,j,l),c in Hd.items():
        for p in range(i+1):
            for q in range(j+1):
                kk=(i-p,j-q,p+q+l+1); out[kk]=out.get(kk,0)+Fr(c*comb(i,p)*comb(j,q),factorial(p+q+l+1))
    return out
# ---------------- exact univariate tools (coeff lists low->high) ----------------
def trim(p):
    p=list(p)
    while len(p)>1 and p[-1]==0: p.pop()
    return p
def to_int(p):
    """positive rational multiple with primitive integer coefficients"""
    p=trim(p)
    den=reduce(lambda a,b:a*b//gcd(a,b),[Fr(c).denominator for c in p],1)
    q=[int(Fr(c)*den) for c in p]
    g=reduce(gcd,[abs(c) for c in q],0)
    return [c//g for c in q] if g>1 else q
def der(p): return [i*p[i] for i in range(1,len(p))] or [0]
def neg_rem(a,b):
    """positive integer multiple of -(a mod b); a,b integer lists, deg b>=1 or const; returns None if remainder zero"""
    a=list(a); db=len(b)-1; lb=b[-1]; s=1 if lb>0 else -1; alb=abs(lb)
    while len(a)-1>=db:
        la=a[-1]; sh=len(a)-1-db
        a=[alb*c for c in a]
        for i in range(db+1): a[i+sh]-=s*la*b[i]
        assert a[-1]==0
        a.pop()
        while len(a)>1 and a[-1]==0: a.pop()
        if not any(a): return None
        g=reduce(gcd,[abs(c) for c in a],0)
        if g>1: a=[c//g for c in a]
    return [-c for c in a]
def sturm(p):
    p=to_int(p); seq=[p]
    if len(p)==1: return seq
    seq.append(to_int(der(p)))
    while len(seq[-1])>1:
        r=neg_rem(seq[-2],seq[-1])
        if r is None: break
        seq.append(r)
    return seq
def sign(x): return (x>0)-(x<0)
def var(signs):
    s=[v for v in signs if v]; return sum(1 for u,v in zip(s,s[1:]) if u!=v)
def ev(p,x):
    r=0
    for c in reversed(p): r=r*x+c
    return r
def n_real(p):
    """number of distinct real roots (valid for any nonzero p)"""
    seq=sturm(p)
    vm=var([sign(q[-1])*(-1 if (len(q)-1)%2 else 1) for q in seq]); vp=var([sign(q[-1]) for q in seq])
    return vm-vp
def all_real_simple(p):
    p=trim(p); return n_real(p)==len(p)-1
def real_rooted(p):
    """all roots real (multiplicity allowed)"""
    p=trim(p)
    if len(p)<=1: return any(p)
    seq=sturm(p); g=seq[-1]   # gcd(p,p') up to scalar
    return n_real(p)==(len(p)-1)-(len(g)-1)
def sqfree_part(p):
    seq=sturm(p); g=seq[-1]
    if len(g)==1: return to_int(p)
    a=[Fr(c) for c in to_int(p)]; q=[Fr(0)]*(len(a)-len(g)+1)
    for dd in range(len(a)-len(g),-1,-1):
        c=a[dd+len(g)-1]/g[-1]; q[dd]=c
        for i in range(len(g)): a[i+dd]-=c*g[i]
    assert not any(a)
    return to_int(q)
def real_root_separators(p):
    """returns (k, pts): k=#distinct real roots, pts = rationals, none a root, hitting every component of R\\roots"""
    sf=sqfree_part(p); seq=sturm(sf); k=n_real(sf)
    if k==0: return 0,[Fr(0)] if ev(sf,0)!=0 else [Fr(1)]
    B=Fr(2+max(abs(c) for c in sf)//abs(sf[-1]))
    V=lambda x: var([sign(ev(q,x)) for q in seq])
    assert V(-B)-V(B)==k
    ivs=[]; stack=[(-B,B,V(-B),V(B))]
    while stack:
        lo,hi,vl,vh=stack.pop()
        if vl-vh==0: continue
        if vl-vh==1: ivs.append((lo,hi)); continue
        mid=(lo+hi)/2; step=(hi-lo)/1024
        while ev(sf,mid)==0: mid+=step
        vm=V(mid); stack.append((lo,mid,vl,vm)); stack.append((mid,hi,vm,vh))
    ivs.sort(); pts=[-B]+[hi for lo,hi in ivs]
    assert all(ev(sf,x)!=0 for x in pts) and len(pts)==k+1
    for i in range(k): assert V(pts[i])-V(pts[i+1])==1
    return k,pts
# ---------------- discriminant via Sylvester determinant ----------------
def det(M):
    M=[[Fr(x) for x in row] for row in M]; n=len(M); d=Fr(1)
    for i in range(n):
        p=next((r for r in range(i,n) if M[r][i]!=0),None)
        if p is None: return Fr(0)
        if p!=i: M[i],M[p]=M[p],M[i]; d=-d
        d*=M[i][i]; inv=1/M[i][i]
        for r in range(i+1,n):
            if M[r][i]!=0:
                f=M[r][i]*inv
                for c in range(i,n): M[r][c]-=f*M[i][c]
    return d
def sylvester_disc(p):
    """det Sylvester(p,p') with formal degrees d, d-1 (p as given, not trimmed)"""
    d=len(p)-1; dp_=[i*p[i] for i in range(1,d+1)]; n=2*d-1
    rows=[[0]*i+list(reversed(p))+[0]*(n-i-d-1) for i in range(d-1)]
    rows+=[[0]*i+list(reversed(dp_))+[0]*(n-i-d) for i in range(d)]
    return det(rows)
def interpolate(xs,ys):
    n=len(xs); c=[Fr(y) for y in ys]
    for j in range(1,n):
        for i in range(n-1,j-1,-1): c[i]=(c[i]-c[i-1])/(xs[i]-xs[i-j])
    poly=[Fr(0)]
    for i in range(n-1,-1,-1):
        new=[Fr(0)]*(len(poly)+1)
        for kk,x in enumerate(poly): new[kk+1]+=x; new[kk]-=x*xs[i]
        new[0]+=c[i]; poly=new
    return trim(poly)
def certify_family(coefs,degbound,label=""):
    """coefs[k] = polynomial in s (coeff list) = coefficient of u^k of p_s(u); requires coefs[-1] a nonzero constant.
    Proves: p_s has only real roots for every real s. Method: Delta(s)=Sylvester disc, deg<=degbound, exact interpolation
    (degbound+1 nodes) + 3 extra check nodes; Sturm-isolate real roots of Delta; p_s has d simple real roots at one sample
    in each component of R minus roots(Delta) => all real simple on components; closure (constant degree) at the roots."""
    t0=time.time(); d=len(coefs)-1
    assert len(trim(coefs[-1]))==1 and coefs[-1][0]!=0, "leading coefficient not a nonzero constant"
    # weighted-degree bound check: deg coefs[k] <= d-k  => deg Delta <= d(d-1)
    assert all(len(trim(c))-1<=d-k for k,c in enumerate(coefs)), "weighted degree hypothesis fails"
    assert degbound>=d*(d-1)
    at=lambda s:[ev(c,Fr(s)) for c in coefs]
    xs=[Fr(i) for i in range(-(degbound//2)-2,degbound-degbound//2+2)]
    ys=[sylvester_disc(at(x)) for x in xs]
    Delta=interpolate(xs[:degbound+1],ys[:degbound+1])
    assert all(ev(Delta,x)==y for x,y in zip(xs,ys))
    if not any(Delta): print(label,"Delta identically 0: INCONCLUSIVE"); return False
    t1=time.time()
    k,pts=real_root_separators(Delta)
    ok=all(all_real_simple(at(x)) for x in pts)
    print(label,"CERTIFIED" if ok else "FAILED","deg_u=%d deg Delta=%d #real roots of Delta=%d samples=%d (interp %.1fs, total %.1fs)"%(d,len(Delta)-1,k,len(pts),t1-t0,time.time()-t0),flush=True)
    return ok
def certA(m,n=None):
    """Q_{m,n}(s,1,r)/r real-rooted in r for all real s"""
    n=m if n is None else n
    Q=Q_from_H(H_tuw(m,n)); d=m+n-1
    coefs=[[Fr(0)]*(d+1) for _ in range(d+1)]
    for (i,j,kk),c in Q.items(): coefs[kk-1][i]+=c
    return certify_family([trim(c) for c in coefs],d*(d-1),"A: Q_{%d,%d}(s,1,r)/r"%(m,n))
def certBD(P,label):
    """P(r,t) dict, nonneg coeffs: u->P(a+u,u) real-rooted for all real a (hyperbolic w.r.t. (1,1,0))"""
    assert all(c>=0 for c in P.values())
    d=max(i+j for i,j in P)
    coefs=[[Fr(0)]*(d+1) for _ in range(d+1)]
    for (i,j),c in P.items():
        for p in range(i+1): coefs[p+j][i-p]+=c*comb(i,p)   # (a+u)^i u^j
    coefs=[trim(c) for c in coefs]
    return certify_family(coefs,d*(d-1),label)
