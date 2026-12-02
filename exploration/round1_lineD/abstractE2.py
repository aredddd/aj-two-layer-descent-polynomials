"""Search for cone-stable P (nonneg coeffs) with E_M P not cone-stable. Careful sampler incl. alpha,beta in {0,tiny,huge}."""
import random, itertools
from core import *
from elib import E
rng=random.Random(8)
AB=[Fr(0),Fr(1,1000),Fr(1,20),Fr(1,3),Fr(1),Fr(3),Fr(20),Fr(1000)]
def cone_fail(P,per=6,extra=40):
    for al in AB:
        for be in AB:
            for _ in range(per):
                A,B=rand_dir(rng,2)
                p=line_restrict(P,[A[0],al*A[0]+be*A[1],A[1]],[B[0],al*B[0]+be*B[1],B[1]])
                if len(p)>1:
                    r,d=count_real_roots(p)
                    if r!=d: return (al,be,A,B)
    return None
mons=[(a,b,c) for a in range(3) for b in range(2) for c in range(2)]
found=0; good=0
for it in range(4000):
    k=rng.randint(4,9)
    P={}
    for mm in rng.sample(mons,k): P[mm]=rng.randint(1,9)
    if max(a for a,b,c in P)==0 or max(b for a,b,c in P)==0: continue
    if cone_fail(P,per=3): continue
    if cone_fail(P,per=8): continue
    good+=1
    for M in (2,3,5):
        Q=E(P,M)
        f=cone_fail(Q,per=8)
        if f:
            found+=1; print("P",P,"cone-stable(numerically) but E_%d P fails at"%M,f,flush=True); break
    if found>=3: break
print("cone-stable samples",good,"counterexamples",found)
