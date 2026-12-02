"""Exact certificate: G_k(r,t) (inverse-series coefficient) is real stable.
u -> G_k(a+u,u) has leading coeff -1 (top form -(rt)^{k-2}); certify real-rooted for all real a via discriminant (ref_lib.certify_family).
Since the top form's hyperbolicity cone is the open positive quadrant, hyperbolicity in direction (1,1) for all base points
implies real-rootedness on every line with positive direction, i.e. real stability."""
from gk2 import *
from gk import Gk
from ref_lib import certify_family
from math import comb
import sys
lo,hi=int(sys.argv[1]),int(sys.argv[2])
G2=Gk2(14); G1=Gk(14)
for k in range(3,15):   # consistency bivariate vs univariate
    d={}
    for (i,j),v in G2[k].items(): d[i+j]=d.get(i+j,0)+v
    assert [d.get(i,0) for i in range(max(d)+1)]==G1[k]
print("bivariate G_k(t,t) == univariate G_k for k=3..14")
for k in range(lo,hi+1):
    P={kk:int(v) for kk,v in G2[k].items()}
    d=max(i+j for i,j in P)
    assert d==2*k-4 and P[(k-2,k-2)]==-1 and sum(1 for (i,j) in P if i+j==d)==1
    coefs=[[Fr(0)]*(d+1) for _ in range(d+1)]
    for (i,j),c in P.items():
        for p in range(i+1): coefs[p+j][i-p]+=c*comb(i,p)
    certify_family([trim(c) for c in coefs],d*(d-1),"G_%d(r,t) stable:"%k)
