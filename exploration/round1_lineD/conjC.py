"""Conjecture C' for Phi_{m,n}(r,sigma,t) (valid words followed by x_0):
 C'_r: Phi(mu+lam*sig, sig, t) stable in (sig,t) for all lam,mu>=0
 C'_t: Phi(r, sig, mu+lam*sig) stable in (r,sig) for all lam,mu>=0
Random exact tests."""
import random, sys
from cert_theta import Phi
from core import *
rng=random.Random(2027)
def rnd():
    u=rng.random()
    if u<.2: return Fr(0)
    if u<.4: return Fr(1,rng.randint(10,2000))
    if u<.8: return Fr(rng.randint(1,12),rng.randint(1,5))
    return Fr(rng.randint(20,3000))
tot=0
for m in range(1,7):
    for n in range(1,7):
        P=Phi(m,n); fr=ft=0; first=None
        for _ in range(250):
            lam,mu=rnd(),rnd()
            A,B=rand_dir(rng,2)
            # C'_r : vars (sig,t)
            p=line_restrict(P,[mu+lam*A[0],A[0],A[1]],[lam*B[0],B[0],B[1]])
            if len(p)>1:
                r,d=count_real_roots(p)
                if r!=d: fr+=1; first=first or ('r',lam,mu,A,B)
            # C'_t : vars (r,sig)
            p=line_restrict(P,[A[0],A[1],mu+lam*A[1]],[B[0],B[1],lam*B[1]])
            if len(p)>1:
                r,d=count_real_roots(p)
                if r!=d: ft+=1; first=first or ('t',lam,mu,A,B)
        tot+=fr+ft
        print((m,n),"C'_r fails",fr,"C'_t fails",ft,first or "",flush=True)
print("TOTAL",tot)
