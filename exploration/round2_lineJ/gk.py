from ser import *
from lib import *
import pickle,os
def Gk(N=14,norm=lambda n:factorial(n)*factorial(n+1),knorm=lambda k:factorial(k)*factorial(k-1),Dl=None):
    D=Dl or ([[1],[1]]+[gen.Dp(n,n) for n in range(2,N)])
    Y=[[Fr(0)]]+[[Fr(c)/norm(n) for c in D[n]] for n in range(N)]
    g=revert(Y,N)
    return {k:[c*knorm(k) for c in trim(g[k])] for k in range(1,N+1)}
def roots(p,prec=40):
    """float approximations of real roots via Sturm isolation + bisection"""
    from ref_lib import real_root_separators
    p=to_int(p)
    k,pts=real_root_separators(p)
    out=[]
    for lo,hi in zip(pts,pts[1:]):
        slo=sign(ev(p,lo))
        for _ in range(prec):
            mid=(lo+hi)/2
            if sign(ev(p,mid))==slo: lo=mid
            else: hi=mid
        out.append(float((lo+hi)/2))
    return out
if __name__=="__main__":
    G=Gk()
    for k in range(3,11):
        p=[int(c) for c in G[k]]
        print(k,"roots:",["%.4g"%x for x in roots(p)])
    for k in range(3,8):
        p=G[k]
        q=line_restrict({(i,):c for i,c in enumerate(p)},[Fr(1)],[Fr(1)])
        print(k,"G_k(1+s) coeffs:",[int(c) for c in q])
