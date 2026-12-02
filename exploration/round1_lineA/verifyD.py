"""Sanity checks of the theorem's consequences with the independent DP aj.D_poly:
D_{m,n} real-rooted (Sturm) and t*D_{m,n} interlaces D_{m,n+1} (f+lam*g real-rooted for lam of both signs)."""
from aj import D_poly
from rr import count_real_roots
from ck import interlace, rr
from fractions import Fraction as F
import sys
for m in (1,2,3,4,5):
    prev=None; out=[]
    for n in range(m,(15 if m<=3 else 13 if m==4 else 11)):
        D=[F(x) for x in D_poly((m,n))]
        ok=rr(D); il=None
        if prev is not None: il=interlace([F(0)]+prev,D)
        out.append("%d:%s%s"%(n,'RR' if ok else 'NOT',"" if il is None else ('/int' if il else '/NOINT')))
        prev=D
    print("m=%d"%m," ".join(out)); sys.stdout.flush()
