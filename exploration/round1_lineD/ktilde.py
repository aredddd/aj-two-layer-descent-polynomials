"""K_{m,n}(a,t,w) = a*t*sum over ALL chain words of shape (m,n) of t^des w^{#bad gaps} a^{#other ascents}.
Claim: K_{m,n+1} = t a (d_a+d_t+d_w) K_{m,n} for n>=m.
k_{m,n}(t',w) := K_{m,n}(1+w, t'+w, w); then k_{m,n+1} = (1+w)(t'+w) d/dw k_{m,n}, and k_{m,n}(t',0) = t' * D_{m,n}(t')."""
import sys, random
from math import comb
from hw import H_poly
from aj import D_poly
from core import *
def K(m,n):
    Hd=H_poly((m,n)); N=m+n
    return {(N-1-i-j+1,i+1,j):c for (i,j),c in Hd.items()}
def T(P):
    R={}
    for (a,t,w),c in P.items():
        for (da,dt,dw,co) in ((-1,0,0,a),(0,-1,0,t),(0,0,-1,w)):
            if co:
                k=(a+da+1,t+dt+1,w+dw); R[k]=R.get(k,0)+co*c
    return R
def ktil(m,n):
    """dict {(i,j)}: coefficient of t'^i w^j in K(1+w,t'+w,w)"""
    R={}
    for (a,t,w),c in K(m,n).items():
        # (1+w)^a (t'+w)^t w^w
        for p in range(a+1):
            for q in range(t+1):
                key=(q,p+(t-q)+w); R[key]=R.get(key,0)+c*comb(a,p)*comb(t,q)
    return R
if __name__=="__main__":
    print("K_{m,n+1}=T K_{m,n} for n>=m:",all(T(K(m,n))==K(m,n+1) for m in range(1,4) for n in range(m,5)),
          " (and for n<m it fails as expected:",[ (m,n) for m in range(2,5) for n in range(1,m) if T(K(m,n))!=K(m,n+1)],")")
    for (m,n) in [(2,2),(2,3),(3,3),(3,5)]:
        k=ktil(m,n); D=D_poly((m,n))
        print((m,n),"k(t',0)=t'*D:",[k.get((i,0),0) for i in range(len(D)+1)]==[0]+D)
    from certify2 import certify_fast
    rng=random.Random(5)
    for m in range(1,int(sys.argv[1])+1):
        k=ktil(m,m)
        # strip monomial factor
        mi=min(i for i,j in k); mj=min(j for i,j in k)
        k2={(i-mi,j-mj):c for (i,j),c in k.items()}
        f=stable_test(k2,150,rng) if max(i+j for i,j in k2)>0 else []
        print("m=%d random-line fails: %d"%(m,len(f)),f[:1],flush=True)
        if not f and max(i+j for i,j in k2)>=2: certify_fast(k2,label="k_{%d,%d}(t',w)"%(m,m))
