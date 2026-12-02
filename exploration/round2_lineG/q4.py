"""pi4 = p|qdg|ce|w : K4_{m,n}(p,u,s,w) = sum over chain words p^{xx-desc} u^{xx-asc+yy-asc+good xy} s^{yy-desc+yx} w^{bad}.
 Q4(x_p,x_u,x_s;r) = sum c_k r^{k+1}/(k+1)!, K4(x_p+r,x_u+r,x_s+r,r)=sum c_k r^k.  Test real-rootedness in r, all shapes.
 variants: nv = no virtual letters, ve = virtual smallest x appended at the end, vb = both virtual."""
import sys, random
from fractions import Fraction as F
sys.path.append('..')
from rr import count_real_roots
from klib import *
from qh2 import dp_nv, Qpoly, trimz
PI4=[0,1,2,1,2,1,3]
def test(K,T,rng,k=4,wi=3):
    bad=0; ex=None
    for i in range(T):
        R=15 if i%2 else 3
        x=[F(rng.randint(-R*4,R*4),4) for _ in range(k)]; x[wi]=F(0)
        p=trimz(Qpoly(K,x)[1:])
        if len(p)>2:
            r,d=count_real_roots(p)
            if r!=d:
                bad+=1; ex=ex or ",".join(str(v) for v in x)
    return bad,ex
def mulv(K,i):
    return {ex[:i]+(ex[i]+1,)+ex[i+1:]:c for ex,c in K.items()}
if __name__=="__main__":
    rng=random.Random(3)
    NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 8
    for N in range(2,NMAX+1):
        for m in range(1,N):
            n=N-m
            Knv=dp_nv(m,n); Kvb=dp(m,n)
            # virtual end only: from vb remove the leading x0 adjacency (q if first is x, g if y) -> both are 'u' under pi4, so K_ve = K_vb/u
            K4=spec(Knv,PI4); K4vb=spec(Kvb,PI4)
            K4ve={ (e[0],e[1]-1,e[2],e[3]):c for e,c in K4vb.items()}
            T=300 if N<=7 else 120
            r1=test(K4,T,rng); r2=test(K4ve,T,rng); r3=test(K4vb,T,rng)
            print((m,n),"nv: %d/%d %s | ve: %d/%d %s | vb: %d/%d %s"%(r1[0],T,r1[1] or "",r2[0],T,r2[1] or "",r3[0],T,r3[1] or ""),flush=True)
