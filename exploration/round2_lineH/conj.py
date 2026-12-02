"""Exact certificates (referee's certBD) for: Phi_n(k;rho,u) stable in (rho,u); H_n(r,t0,w) stable in (r,w), t0>0.
Random-line evidence for the per-level version Phi_n^{(k)}(rho;u_1..u_k)."""
from hl import *
from stab import *
from stab2 import mv
from ref_lib import certBD
import random,sys
rng=random.Random(2026)
N=int(sys.argv[1]) if len(sys.argv)>1 else 6
allok=True
for n in range(2,N+1):
    H=H3(n)
    for k in (1,2,3,4,5,7,10,2*n+3):
        allok&=certBD(Phi(n,k,H),"Phi_%d(k=%d;rho,u)"%(n,k))
    for t0 in (Fr(1,7),Fr(1),Fr(5)):
        P={}
        for (a,f,b),c in H.items(): P[(a,b)]=P.get((a,b),0)+c*t0**f
        allok&=certBD(P,"H_%d(r,t0=%s,w)"%(n,t0))
    for w0 in (Fr(1,3),Fr(1),Fr(4)):
        P={}
        for (a,f,b),c in H.items(): P[(a,f)]=P.get((a,f),0)+c*w0**b
        ok=fails(P,150,rng)[0]
        print("   H_%d(r,t,w0=%s) in (r,t): line fails %d/150"%(n,w0,ok))
    for r0 in (Fr(1,3),Fr(1),Fr(4)):
        P={}
        for (a,f,b),c in H.items(): P[(f,b)]=P.get((f,b),0)+c*r0**a
        ok=fails(P,150,rng)[0]
        print("   H_%d(r0=%s,t,w) in (t,w): line fails %d/150"%(n,r0,ok))
print("ALL CERTIFIED:",allok)
print("== per-level u_c + global rho: fails/400")
for n,k in ((2,2),(3,2),(4,2),(5,2),(6,2),(2,3),(3,3),(4,3),(5,3),(3,4),(4,4),(3,5)):
    print("  n=%d k=%d: %d"%(n,k,fails(mv(n,k,'bR'),400,rng)[0]),flush=True)
