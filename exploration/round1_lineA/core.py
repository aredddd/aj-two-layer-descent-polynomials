"""Two-layer chain words with full adjacency-type statistics.
types: 0 a=xx asc, 1 b=xx des, 2 g=xy good asc, 3 w=xy bad asc, 4 c=yx des, 5 p=yy asc, 6 q=yy des"""
from fractions import Fraction as F
from functools import lru_cache
from rr import count_real_roots, trim
import pickle, os
def full(m,n):
    fn="full_%d_%d.pkl"%(m,n)
    if os.path.exists(fn): return pickle.load(open(fn,'rb'))
    fx=(1<<m)-1; fy=(1<<n)-1
    @lru_cache(None)
    def rec(ux,uy,lay,lab):
        if ux==fx and uy==fy: return {(0,)*7:1}
        res={}
        def add(tp,sub):
            for e,c in sub.items():
                if tp is not None:
                    e=e[:tp]+(e[tp]+1,)+e[tp+1:]
                res[e]=res.get(e,0)+c
        for i in range(m):
            if not ux>>i&1:
                tp=None if lay<0 else (4 if lay==1 else (0 if i>lab else 1))
                add(tp,rec(ux|1<<i,uy,0,i))
        for j in range(n):
            if not uy>>j&1 and (j>=m or ux>>j&1):
                tp=None if lay<0 else ((2 if j>=lab else 3) if lay==0 else (5 if j>lab else 6))
                add(tp,rec(ux,uy|1<<j,1,j))
        return res
    r=rec(0,0,-1,-1); pickle.dump(r,open(fn,'wb')); return r
def spec(fl,mp,nv):
    """mp: list of 7 exponent-vectors (tuples len nv) ; returns dict in nv variables"""
    out={}
    for e,c in fl.items():
        k=[0]*nv
        for i in range(7):
            if e[i]:
                for v in range(nv): k[v]+=e[i]*mp[i][v]
        k=tuple(k); out[k]=out.get(k,0)+c
    return {k:c for k,c in out.items() if c}
# (t,u,w) convention A: des->t, good asc->u, bad->w
MAP_A=[(0,1,0),(1,0,0),(0,1,0),(0,0,1),(1,0,0),(0,1,0),(1,0,0)]
MAP_B=[(0,1,0),(1,0,0),(0,1,0),(0,1,1),(1,0,0),(0,1,0),(1,0,0)]
# (s,t,u,w): s des landing on x, t des landing on y
MAP_A4=[(0,0,1,0),(1,0,0,0),(0,0,1,0),(0,0,0,1),(1,0,0,0),(0,0,1,0),(0,1,0,0)]
MAP_B4=[(0,0,1,0),(1,0,0,0),(0,0,1,0),(0,0,1,1),(1,0,0,0),(0,0,1,0),(0,1,0,0)]
def restrict(P,a,b):
    """univariate r -> P(a+r b), exact"""
    nv=len(a); tot=[F(0)]
    cache={}
    def lp(v,e):
        if (v,e) not in cache:
            r=[F(1)]
            for _ in range(e):
                r2=[F(0)]*(len(r)+1)
                for i,x in enumerate(r): r2[i]+=x*a[v]; r2[i+1]+=x*b[v]
                r=r2
            cache[(v,e)]=r
        return cache[(v,e)]
    def mul(p,q):
        r=[F(0)]*(len(p)+len(q)-1)
        for i,x in enumerate(p):
            if x:
                for j,y in enumerate(q): r[i+j]+=x*y
        return r
    for k,c in P.items():
        term=[F(c)]
        for v in range(nv):
            if k[v]: term=mul(term,lp(v,k[v]))
        if len(term)>len(tot): tot+= [F(0)]*(len(term)-len(tot))
        for i,x in enumerate(term): tot[i]+=x
    return trim(tot)
def rr_line(P,a,b):
    p=restrict(P,a,b)
    if len(p)<=1: return True
    r,n=count_real_roots(p); return r==n
def padd(P,Q,c=1):
    R=dict(P)
    for k,v in Q.items(): R[k]=R.get(k,0)+c*v
    return {k:v for k,v in R.items() if v}
def pmulm(P,mono,c=1):
    return {tuple(x+y for x,y in zip(k,mono)):v*c for k,v in P.items()}
def pdiff(P,i):
    return {k[:i]+(k[i]-1,)+k[i+1:]:v*k[i] for k,v in P.items() if k[i]}
def show(P,names):
    return " + ".join("%s*%s"%(c,"".join("%s^%d"%(n,e) for n,e in zip(names,k) if e)) for k,c in sorted(P.items()))
