"""Q4 as a homogeneous polynomial in (a,b,c,r):  K4(a+r,b+r,c+r,r)=sum c_k(a,b,c) r^k,  Q4=sum c_k r^{k+1}/(k+1)!.
 Tests: (i) hyperbolicity in e_r (real-rooted in r for random real a,b,c)  (ii) stability (random lines, positive directions)."""
import sys, random
from fractions import Fraction as F
from math import factorial, comb
sys.path.append('..')
from rr import count_real_roots
from klib import *
from qh2 import dp_nv
from gscan import line_poly, stable_test
PI4=[0,1,2,1,2,1,3]
def K4(m,n,variant):
    if variant=='nv': return spec(dp_nv(m,n),PI4)
    K=spec(dp(m,n),PI4)
    if variant=='vb': return K
    return {(e[0],e[1]-1,e[2],e[3]):c for e,c in K.items()}   # 've'
def Q4(K,mode='Q'):
    """returns integer dict in (a,b,c,r), scaled by (deg+1)!"""
    deg=sum(next(iter(K)))
    res={}
    for (i,j,l,w),cf in K.items():
        # (a+r)^i (b+r)^j (c+r)^l r^w
        for x in range(i+1):
            for y in range(j+1):
                for z in range(l+1):
                    k=(i-x)+(j-y)+(l-z)+w
                    c=cf*comb(i,x)*comb(j,y)*comb(l,z)
                    if mode=='Q': key=(x,y,z,k+1); c*=factorial(deg+1)//factorial(k+1)
                    elif mode=='Z':
                        if k==0: continue
                        key=(x,y,z,k); c*=factorial(deg)//factorial(k-1)
                    else: key=(x,y,z,k)
                    res[key]=res.get(key,0)+c
    return {k:v for k,v in res.items() if v}
def hyp_r(Q,T,rng):
    bad=0
    for i in range(T):
        R=15 if i%2 else 3
        a=[rng.randint(-R*4,R*4) for _ in range(3)]+[0]
        p=line_poly(Q,a,[0,0,0,1])
        z=0
        while p[z]==0: z+=1
        p=p[z:]
        if len(p)>2:
            r,d=count_real_roots(p)
            if r!=d: bad+=1
    return bad
def stab(Q,T,rng):
    bad=0
    for _ in range(T):
        a=[rng.randint(-12,12) for _ in range(4)]; b=[rng.randint(1,12) for _ in range(4)]
        p=line_poly(Q,a,b)
        if len(p)>2:
            r,d=count_real_roots(p)
            if r!=d: bad+=1
    return bad
if __name__=="__main__":
    rng=random.Random(99)
    NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 8
    for N in range(2,NMAX+1):
        for m in range(1,N):
            n=N-m; T=200 if N<=7 else 80; out=[]
            for v in ('nv','ve','vb'):
                Q=Q4(K4(m,n,v))
                out.append("%s: hyp_r fail %d, stable fail %d"%(v,hyp_r(Q,T,rng),stab(Q,T,rng)))
            Z=Q4(K4(m,n,'vb'),'Z'); out.append("Z(vb): hyp_r fail %d, stable fail %d"%(hyp_r(Z,T,rng),stab(Z,T,rng)))
            print((m,n),"/%d | "%T," | ".join(out),flush=True)
