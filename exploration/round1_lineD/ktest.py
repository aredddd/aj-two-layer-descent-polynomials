"""K_{m,n}(a,t,w): all chain words; descents t, bad gaps w, other ascents a. Test 3-var stability and the recursion
K_{m,n+1}*t = t a (d_a+d_t+d_w) (t K_{m,n}) for n>=m."""
import random
from hw import H_poly
from core import *
rng=random.Random(41)
def K(m,n):
    Hd=H_poly((m,n)); N=m+n
    return {(N-1-i-j,i+1,j):c for (i,j),c in Hd.items()}   # extra boundary descent factor t
def T(P):
    R={}
    for (a,t,w),c in P.items():
        for (da,dt,dw,co) in ((-1,0,0,a),(0,-1,0,t),(0,0,-1,w)):
            if co:
                k=(a+da+1,t+dt+1,w+dw); R[k]=R.get(k,0)+co*c
    return R
if __name__=="__main__":
    print("recursion K_{m,n+1}=T K_{m,n}:",{(m,n):T(K(m,n))==K(m,n+1) for m in range(1,4) for n in range(1,5)})
    for sh in [(1,1),(2,2),(3,3),(4,4),(5,5),(1,2),(2,3),(3,4),(2,4),(2,1),(3,2),(4,3),(4,2)]:
        P=K(*sh)
        f=stable_test(P,300,rng)
        # also inhomogeneous (t,w) with a=1
        print(sh,"3-var (a,t,w) fails/300:",len(f),f[:1],flush=True)
