"""A-line (Borel) property for NON-virtual K_{m,n} (plain chain words, 7 adjacency types):
 G(x;r)=K(x+r*1)=sum c_k r^k, Q=sum c_k r^{k+1}/(k+1)!.  On any partition with g~d, e~c (TY 'A-type'):
 K_{m,n+1} = d_1(z_s z_h K)  and  Q_{m,n+1} = r(1+x_s d_r)(1+x_h d_r) Q_{m,n}   (n>=m).  Checked below, then
 real-rootedness of Q in r for random real x is tested on several partitions."""
import sys, random, itertools
from fractions import Fraction as F
from math import factorial
sys.path.append('..')
from rr import count_real_roots
from klib import *
from gscan import line_poly
def dp_nv(m,n):
    k=min(m,n); N=m+n
    letters=[('x',i) for i in range(1,m+1)]+[('y',i) for i in range(1,n+1)]
    cur={(0,-1):{(0,)*7:1}}
    for step in range(N):
        nxt={}
        for (mask,last),poly in cur.items():
            for j in range(N):
                if mask>>j&1: continue
                l=letters[j]
                if l[0]=='y' and l[1]<=k and not (mask>>(l[1]-1)&1): continue
                tgt=nxt.setdefault((mask|1<<j,j),{})
                if last<0:
                    for ex,cf in poly.items(): tgt[ex]=tgt.get(ex,0)+cf
                else:
                    t=adj(letters[last],l)
                    for ex,cf in poly.items():
                        e2=ex[:t]+(ex[t]+1,)+ex[t+1:]; tgt[e2]=tgt.get(e2,0)+cf
        cur=nxt
    res={}
    for poly in cur.values():
        for ex,cf in poly.items(): res[ex]=res.get(ex,0)+cf
    return res
def Qpoly(poly,x):
    p=line_poly(poly,x,[1]*len(x))
    return [F(0)]+[F(c,factorial(i+1)) for i,c in enumerate(p)]
def der(p): return [i*p[i] for i in range(1,len(p))] or [F(0)]
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def trimz(p):
    p=list(p)
    while len(p)>1 and p[-1]==0: p.pop()
    return p
if __name__=="__main__":
    assert dp_nv(2,2)==brute(2,2,False) and dp_nv(3,2)==brute(3,2,False) and dp_nv(2,3)==brute(2,3,False) and dp_nv(3,3)==brute(3,3,False)
    rng=random.Random(5)
    piy=[0,1,2,3,2,3,4]   # p|q|s=ce|h=dg|w
    ok=True
    for (m,n) in [(1,1),(2,2),(2,3),(3,3),(1,3),(3,4)]:
        K=spec(dp_nv(m,n),piy); K1=spec(dp_nv(m,n+1),piy)
        for _ in range(5):
            x=[rng.randint(-6,6) for _ in range(5)]
            Q=Qpoly(K,x); Q1=Qpoly(K1,x)
            f=padd(Q,[x[3]*c for c in der(Q)]); f=padd(f,[x[2]*c for c in der(f)])
            if trimz([F(0)]+f)!=trimz(Q1): ok=False
    print("Q_{m,n+1}=r(1+x_s d_r)(1+x_h d_r)Q_{m,n} on pi_y=p|q|ce|dg|w, shapes n>=m up to (3,4):",ok)
    parts={"H pce|qdg|w":[0,1,0,1,0,1,2],"pi_y p|q|ce|dg|w":[0,1,2,3,2,3,4],"p|qdg|ce|w":[0,1,2,1,2,1,3],"pce|q|dg|w":[0,1,0,2,0,2,3],
           "pq|ce|dg|w":[0,0,1,2,1,2,3],"p|q|ce|dgw":[0,1,2,3,2,3,3],"pw|q|ce|dg":[0,1,2,3,2,3,0],"pce|qdg|w (=H) n=5":None}
    for nm,sub in parts.items():
        if sub is None: continue
        k=max(sub)+1; res=[]
        for n in (2,3,4):
            K=spec(dp_nv(n,n),sub); bad=0; T=400
            for _ in range(T):
                x=[rng.randint(-15,15) for _ in range(k)]
                p=trimz(Qpoly(K,x)[1:])
                if len(p)>2:
                    r,d=count_real_roots(p)
                    if r!=d: bad+=1
            res.append("n=%d: %d/%d fail"%(n,bad,T))
        print(nm,"| Q real-rooted in r, random integer x |"," ; ".join(res))
