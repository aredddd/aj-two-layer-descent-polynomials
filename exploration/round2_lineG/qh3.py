"""Same as qh2 but with the base point restricted to x_w = 0 (the A-line normalisation: w = r).
 Q5_{n,n}(x_p,x_q,x_s,x_h; r) := Borel of K_{n,n}|pi_y (x_p+r, x_q+r, x_s+r, x_h+r, r)."""
import sys, random
from fractions import Fraction as F
sys.path.append('..')
from rr import count_real_roots
from klib import *
from qh2 import dp_nv, Qpoly, trimz
rng=random.Random(5)
parts={"H pce|qdg|w":[0,1,0,1,0,1,2],"pi_y p|q|ce|dg|w":[0,1,2,3,2,3,4],"p|qdg|ce|w":[0,1,2,1,2,1,3],"pce|q|dg|w":[0,1,0,2,0,2,3],
       "pq|ce|dg|w":[0,0,1,2,1,2,3],"pc|qd|e|g|w (TY not A-type)":[0,1,0,1,2,3,4]}
import sys
NS=(2,3,4,5) if len(sys.argv)>1 else (2,3,4)
Ks={n:dp_nv(n,n) for n in NS}
for nm,sub in parts.items():
    k=max(sub)+1; res=[]
    for n in NS:
        K=spec(Ks[n],sub); bad=0; T=600 if n<5 else 200; ex=None
        for i in range(T):
            R=15 if i%2 else 3
            x=[F(rng.randint(-R*4,R*4),4) for _ in range(k)]; x[sub[W]]=F(0)
            p=trimz(Qpoly(K,x)[1:])
            if len(p)>2:
                r,d=count_real_roots(p)
                if r!=d:
                    bad+=1
                    if ex is None: ex=[str(v) for v in x]
        res.append("n=%d: %d/%d fail%s"%(n,bad,T,"" if ex is None else " e.g. x="+",".join(ex)))
    print(nm,"|"," ; ".join(res),flush=True)
