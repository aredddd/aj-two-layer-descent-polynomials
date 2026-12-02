import sys
sys.path.insert(0,'../lineJ')
from pk import *
import gen
for n in range(1,6):
    P=gen.F(n,n); print(n,"F",sorted(P.items()))
    p=pkt(n)
    for i in range(n):
        print("  k^%d:"%i,[str(p.get((i,j),0)) for j in range(n+1)])
    # total in k
    print("  p(k,1):",[str(sum(c for (i,j),c in p.items() if i==ii)) for ii in range(n)])
    for k in range(0,5):
        print("  k=%d"%k,[str(sum(c*k**i for (i,j),c in p.items() if j==jj)) for jj in range(n+1)])
