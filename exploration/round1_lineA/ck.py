"""c_k(t) = [r^k] H^h(t+r,1+r,r).  Check real-rootedness and pairwise interlacing."""
from cand import *
from math import comb
def cks(m,n):
    K=base(m,n); d=m+n-1
    out=[[F(0)]*(d+1) for _ in range(d+1)]  # out[k][i] coeff t^i
    for (i,j,l),c in K.items():
        # (t+r)^i (1+r)^j r^l
        for a in range(i+1):
            for b in range(j+1):
                out[a+b+l][i-a]+=c*comb(i,a)*comb(j,b)
    return [trim(p) for p in out]
def pmul(p,q):
    r=[F(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): r[i+j]+=x*y
    return r
def padd1(p,q,c=1):
    n=max(len(p),len(q)); return trim([(p[i] if i<len(p) else 0)+c*(q[i] if i<len(q) else 0) for i in range(n)])
def rr(p):
    if len(trim(p))<=1: return True
    r,n=count_real_roots(p); return r==n
def interlace(f,g):
    """common interlacing test: f + lam*g real rooted for several lam of both signs (necessary+essentially sufficient: Obreschkoff)"""
    for lam in [F(1,100),F(1,7),F(1,2),1,2,7,100]:
        for s in (1,-1):
            if not rr(padd1(f,g,s*lam)): return False
    return True
if __name__=="__main__":
    for (m,n) in SHAPES+[(5,5),(4,5)]:
        c=cks(m,n); d=m+n-1
        rrs=[rr(p) for p in c]
        adj=[interlace(c[k],c[k+1]) for k in range(d)]
        allp=all(interlace(c[i],c[j]) for i in range(d+1) for j in range(i+1,d+1))
        print((m,n),"degs",[len(p)-1 for p in c],"RR",''.join('Y' if x else 'n' for x in rrs),"adj",''.join('Y' if x else 'n' for x in adj),"allpairs",allp)
