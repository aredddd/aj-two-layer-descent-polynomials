from lev import badcount
from poly import *
import sys
for n in range(1,5):
    K=2*n+2
    data=[badcount(n,n,k) for k in range(1,K+1)]
    for j in range(0,n):
        ys=[F(d[j]) if j<len(d) else F(0) for d in data]
        p=interp([F(k) for k in range(1,K+1)],ys)
        rts,res=rat_roots(p)
        print("n",n,"bad",j,"deg",len(p)-1,"values k=1..",[int(y) for y in ys[:6]],"roots",[str(r) for r in rts],"resid",[str(c) for c in res], "vals at 0,-1,-2,-3:",[str(ev(p,F(-x))) for x in range(0,4)])
