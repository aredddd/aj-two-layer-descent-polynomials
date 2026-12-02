import sys
from certify2 import certify_fast
from cert_theta import Theta_over_t
from core import F2
mode=sys.argv[1]
if mode=="theta":
    for n in range(2,int(sys.argv[2])+1):
        certify_fast(Theta_over_t(n,n),label="Theta_{%d,%d}(r,t)/t"%(n,n))
elif mode=="F":
    N=int(sys.argv[2]); bad=0; cnt=0
    for m in range(1,N+1):
        for n in range(1,N+1):
            P=F2(m,n)
            mi=min(i for i,j in P); mj=min(j for i,j in P)
            P={(i-mi,j-mj):c for (i,j),c in P.items()}
            if max(i+j for i,j in P)<2:
                print("F_{%d,%d}: degree<=1 after removing monomial factor, trivially stable"%(m,n)); continue
            ok=certify_fast(P,label="F_{%d,%d}(s,t)"%(m,n)); cnt+=1; bad+=(not ok)
    print("certified",cnt-bad,"of",cnt)
