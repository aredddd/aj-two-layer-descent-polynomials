from certify import *
from core import F2
for m in range(1,7):
    for n in range(1,7):
        P=F2(m,n)
        # strip monomial factors s^i t^j
        mi=min(i for i,j in P); mj=min(j for i,j in P)
        P={(i-mi,j-mj):c for (i,j),c in P.items()}
        if max(i+j for i,j in P)<1: print("F_{%d,%d} monomial/trivial"%(m,n)); continue
        certify(P,label="F_{%d,%d}(s,t)"%(m,n))
