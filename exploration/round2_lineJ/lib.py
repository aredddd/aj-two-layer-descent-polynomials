import sys
sys.path.insert(0,'../referee')
from ref_lib import n_real, all_real_simple, real_rooted, sturm, sign, var, ev, trim, to_int, real_root_separators
from fractions import Fraction as Fr
import gen
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r
def padd(a,b,c=1):
    r=[0]*max(len(a),len(b))
    for i,x in enumerate(a): r[i]+=x
    for i,x in enumerate(b): r[i]+=c*x
    return r
def interlace(p,q):
    """True iff p,q real-rooted and p+lam*q real-rooted for several lam of both signs is replaced by exact criterion:
    roots interlace (weakly) iff p*q' - p'*q has constant sign on R (Hermite-Kakeya-Obreschkoff via Wronskian) -- we test
    Wronskian has no real root of odd multiplicity: via real-rootedness of p+lam q for lam in a spread of values (necessary) AND
    exact check that W=p q'-p' q is semidefinite: squarefree part has no sign change -> count sign changes at separators."""
    from ref_lib import der
    W=padd(pmul(p,der(q)),pmul(der(p),q),-1)
    W=trim(W)
    if not any(W): return True
    k,pts=real_root_separators(W)
    s=set(sign(ev(W,x)) for x in pts)
    return len(s)==1
def line_restrict(P,A,Bv):
    """P dict exps->coef; u -> P(A+u*Bv), exact coefficient list"""
    k=len(A); out=[Fr(0)]
    cache={}
    def pw(i,e):
        if (i,e) not in cache:
            r=[Fr(1)]
            for _ in range(e): r=pmul(r,[Fr(A[i]),Fr(Bv[i])])
            cache[(i,e)]=r
        return cache[(i,e)]
    for e,c in P.items():
        p=[Fr(c)]
        for i in range(k):
            if e[i]: p=pmul(p,pw(i,e[i]))
        out=padd(out,p)
    return trim(out)
def stable_fails(P,trials,rng,nonneg_dirs=True):
    k=len(next(iter(P))); f=[]
    for _ in range(trials):
        A=[Fr(rng.randint(-40,40),rng.randint(1,8)) for _ in range(k)]
        Bv=[]
        for _ in range(k):
            u=rng.random()
            Bv.append(Fr(rng.randint(1,9),rng.randint(1,4)) if u<.5 else (Fr(1,rng.randint(20,5000)) if u<.75 else Fr(rng.randint(20,5000))))
        p=line_restrict(P,A,Bv)
        if len(p)>1 and not real_rooted(p): f.append((A,Bv))
    return f
