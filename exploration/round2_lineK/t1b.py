"""Task 1 details: positive bases to n=13, pairwise interlacing, factorizations, totals p_n(k,1), special values."""
from kl import *
from t4 import rel
from ref_lib import interpolate
def fd(n,shift):
    """Delta^j p_n(shift), j=0..n-1 (t-polys)"""
    p=P(n); vals=[at_k(p,k+shift) for k in range(n)]
    out=[]
    cur=vals
    for j in range(n):
        out.append(cur[0]); cur=[[a-b for a,b in zip(cur[i+1],cur[i])] for i in range(len(cur)-1)]
    return out
for n in range(2,14):
    p=P(n)
    kc=kcoef(p); d0=fd(n,0); d1=fd(n,1)
    res=[]
    for nm,cs in (('k^j',kc),('C(k,j)',d0),('C(k-1,j)',d1)):
        pos=all(all(x>=0 for x in c) for c in cs)
        cons=[rel(cs[j],cs[j+1]) for j in range(n-1)]
        pw={rel(cs[i],cs[j]) for i in range(n) for j in range(i+1,n)} if n<=10 else {'?'}
        res.append("%s: pos=%s consec=%s pairwise=%s"%(nm,pos,sorted(set(cons)),sorted(pw)))
    tot=clr(at_t(p,1)); 
    print("n=%d | "%n+" | ".join(res))
    print("      p_n(k,1): %s ; real k-roots %d of %d ; p_n(-1,t)=(-1)^(n-1)A_n: %s ; [t^0]=k^(n-1): %s"%(fdesc(tot),n_real(tot),n-1,
        [abs(x) for x in at_k(p,-1)][:n]==[sum((-1)**i*comb(n+1,i)*(j+1-i)**n for i in range(j+2)) for j in range(n)],
        all(p.get((i,0),0)==(1 if i==n-1 else 0) for i in range(n))),flush=True)
    if n<=8:
        print("      factor patterns k^j-coefs:",[fdesc(c) for c in kc])
