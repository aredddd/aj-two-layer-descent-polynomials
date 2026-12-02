"""lineH library: own brute-force enumerator + level transforms."""
import sys, os
from fractions import Fraction as Fr
from itertools import permutations
from math import comb, factorial
sys.path.insert(0,'../round2/lineJ')
sys.path.insert(0,'../referee')

def valid_words(n, m=None):
    """valid words of shape (m,n) (default m=n). letters: ('x',i) -> i-1 in 0..m-1 ; ('y',j) -> m+j-1.
    own enumerator straight from the definition (DFS)."""
    m = n if m is None else m
    k=min(m,n); N=m+n; out=[]
    w=[]
    used=[False]*N
    def rec():
        if len(w)==N: out.append(tuple(w)); return
        last=w[-1] if w else -1
        for a in range(N):
            if used[a]: continue
            if a>=m:
                j=a-m
                if j<k and not used[j]: continue      # chain
                if 0<=last<m and j<last: continue      # bad gap x_s y_t, t<s
            used[a]=True; w.append(a); rec(); w.pop(); used[a]=False
    rec(); return out
def stats(w,m):
    """(xx descents, yx adjacencies, yy descents)"""
    xx=yx=yy=0
    for a,b in zip(w,w[1:]):
        if a<m and b<m and a>b: xx+=1
        elif a>=m and b<m: yx+=1
        elif a>=m and b>=m and a>b: yy+=1
    return xx,yx,yy
def F3(n,m=None):
    m = n if m is None else m
    o={}
    for w in valid_words(n,m):
        s=stats(w,m); o[s]=o.get(s,0)+1
    return o
def Frt(n):
    o={}
    for (a,b,c),v in F3(n).items(): o[(a,b+c)]=o.get((a,b+c),0)+v
    return o
def binom(a,b):
    """generalised binomial C(a,b), a any integer/Fraction, b>=0 int"""
    r=Fr(1)
    for x in range(b): r*=Fr(a-x,x+1)
    return r
# ---- univariate poly helpers (lists, low->high, Fractions)
def trim(p):
    p=list(p)
    while p and p[-1]==0: p.pop()
    return p
def padd(a,b,c=1):
    r=[Fr(0)]*max(len(a),len(b))
    for i,x in enumerate(a): r[i]+=x
    for i,x in enumerate(b): r[i]+=c*x
    return trim(r)
def pmul(a,b):
    if not a or not b: return []
    r=[Fr(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return trim(r)
def pdivmod(a,b):
    a=[Fr(x) for x in a]; b=trim(b); q=[Fr(0)]*max(0,len(a)-len(b)+1)
    while len(a)>=len(b) and a:
        c=a[-1]/b[-1]; d=len(a)-len(b); q[d]=c
        for i,x in enumerate(b): a[i+d]-=c*x
        a=trim(a)
    return trim(q),a
def pgcd(a,b):
    a=trim(a); b=trim(b)
    while b:
        a,b=b,pdivmod(a,b)[1]
    return [x/a[-1] for x in a] if a else []
def pev(p,x):
    r=Fr(0)
    for c in reversed(p): r=r*x+c
    return r
def interp(xs,ys):
    """Lagrange -> coefficient list"""
    n=len(xs); res=[]
    for i in range(n):
        num=[Fr(1)]; den=Fr(1)
        for j in range(n):
            if j!=i:
                num=pmul(num,[-Fr(xs[j]),Fr(1)]); den*=Fr(xs[i]-xs[j])
        res=padd(res,[c*ys[i]/den for c in num])
    return res+[Fr(0)]*(n-len(res))
def binom_poly(shift,d):
    """polynomial in k: C(k+shift, d)"""
    p=[Fr(1)]
    for x in range(d): p=pmul(p,[Fr(shift-x,x+1),Fr(1,x+1)])
    return p
def level_poly(P, var, a):
    """P dict {(i,j)}; returns dict {(e, other)} : coefficient of K^e (other var exponent kept) of
       [v^K] P/(1-v)^a  where v = variable number `var` (0 or 1). Requires deg_v P <= a-1 ... valid for K>=0 if deg<=a-1,
       else valid for K >= deg-a+1."""
    out={}
    for key,c in P.items():
        d=key[var]; o=key[1-var]
        bp=binom_poly(a-1-d,a-1)   # C(K-d+a-1,a-1)
        for e,x in enumerate(bp):
            if x: out[(e,o)]=out.get((e,o),0)+c*x
    return {k:v for k,v in out.items() if v}
def rational_roots(p,B=60):
    """roots a/b with |a|<=B*?; simple search over small rationals"""
    roots=[]; p=trim(p)
    cands=set()
    for b in range(1,13):
        for a in range(-B*b,B*b+1): cands.add(Fr(a,b))
    for c in sorted(cands):
        while len(p)>1 and pev(p,c)==0:
            roots.append(c); p,_=pdivmod(p,[-c,Fr(1)])
    return roots,p
def fmt_fac(p,var='k'):
    p=trim(p)
    if not p: return "0"
    roots,rest=rational_roots(p)
    lead=rest[-1]; rest=[x/lead for x in rest]
    s=str(lead)
    from collections import Counter
    for c,m in sorted(Counter(roots).items()):
        s+=" (%s%+g)"%(var,-float(c)) if (-c).denominator>1 else " (%s%+d)"%(var,int(-c))
        if m>1: s+="^%d"%m
    if len(rest)>1: s+=" [deg %d: %s]"%(len(rest)-1," ".join(str(x) for x in rest))
    return s
