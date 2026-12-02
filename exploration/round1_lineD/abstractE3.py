"""Abstract test (no t): property C_r: P(mu+lam*sig, sig) real-rooted in sig for all lam,mu>=0.
Search for P with C_r (on a fine grid) such that E_M P violates C_r."""
import random
from core import *
rng=random.Random(4)
G=[Fr(0),Fr(1,200),Fr(1,20),Fr(1,5),Fr(1,2),Fr(1),Fr(2),Fr(5),Fr(20),Fr(200)]
def Cr_fail(P,grid=G):
    # P dict {(a,k):coef} r^a sig^k
    for lam in grid:
        for mu in grid:
            # substitute r = mu + lam*s
            dr=max(a for a,k in P)
            pw=[[Fr(1)]]
            for _ in range(dr):
                p=pw[-1]; q=[Fr(0)]*(len(p)+1)
                for j,x in enumerate(p): q[j]+=x*mu; q[j+1]+=x*lam
                pw.append(q)
            tot=[Fr(0)]*(dr+max(k for a,k in P)+1)
            for (a,k),c in P.items():
                for j,x in enumerate(pw[a]): tot[j+k]+=c*x
            tot=trim(tot)
            if len(tot)>1:
                r,d=count_real_roots(tot)
                if r!=d: return (lam,mu)
    return None
def E2(P,M):
    R={}
    for (a,k),v in P.items():
        for key,co in (((a+1,k),M-a),((a,k),a)):
            if co: R[key]=R.get(key,0)+co*v
    return R
import itertools
fine=sorted(set(G+[Fr(a,b) for a in range(1,12) for b in (1,3,7,30)]))
found=0; good=0
for it in range(200000):
    dr=rng.choice([2,2,3]); ds=rng.choice([1,2,2,3])
    P={}
    for a in range(dr+1):
        for k in range(ds+1):
            if rng.random()<.7: P[(a,k)]=rng.randint(1,12)
    if not P or max(a for a,k in P)<2 or max(k for a,k in P)<1: continue
    if Cr_fail(P): continue
    if Cr_fail(P,fine): continue
    good+=1
    for M in range(dr,dr+3):
        f=Cr_fail(E2(P,M),fine)
        if f:
            found+=1; print("P",P,"has C_r on grid; E_%d P fails at (lam,mu)="%M,f,flush=True); break
    if found>=3 or good>=400: break
print("C_r samples",good,"counterexamples",found)
