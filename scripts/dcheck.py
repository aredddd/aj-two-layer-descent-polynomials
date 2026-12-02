"""Sturm test of D_{m,n} for all m+n<=NMAX with own DP; compare to brute force for m+n<=9; cross-check A and B recurrences."""
import sys,time
from ref_lib import *
import brute
NMAX=int(sys.argv[1])
t0=time.time(); bad=[]; cnt=0; Ds={}
for N in range(2,NMAX+1):
    for m in range(1,N):
        n=N-m; p=D_poly(m,n); Ds[(m,n)]=p; cnt+=1
        if N<=9: assert p==brute.D(m,n),(m,n)
        if not real_rooted(p): bad.append((m,n))
    print("N=%d done %.0fs"%(N,time.time()-t0),flush=True)
print("shapes tested:",cnt,"NOT real-rooted:",bad)
# sanity that my Sturm can say no
assert not real_rooted([1,0,1]) and real_rooted([0,0,1,2,1]) and not real_rooted([1,1,1,1]) and real_rooted([-1,0,1])
# multiplicities / simple roots info
ns=[(s) for s,p in Ds.items() if not all_real_simple(p)]
print("shapes whose D has a multiple root:",ns)
