import random, pickle, time, sys, os
from core import *
rng=random.Random(2026)
cache={}
shapes=[(m,n) for m in range(1,7) for n in range(1,7)]+[(7,7),(7,6),(6,7)]
tot_f=0
for (m,n) in shapes:
    t0=time.time()
    P=F2(m,n); cache[(m,n)]=P
    t1=time.time()
    fails=stable_test(P,240,rng)
    # extra: structured directions (axis-ish lines, lines through special points)
    extra=0
    for _ in range(60):
        A=[Fr(rng.randint(-3,3),rng.randint(1,3)) for _ in range(2)]
        e=rng.randint(3,9)
        B=[Fr(1),Fr(10)**(-e)] if rng.random()<.5 else [Fr(10)**(-e),Fr(1)]
        p=line_restrict(P,A,B)
        if len(p)>1:
            r,d=count_real_roots(p)
            if r!=d: fails.append((A,B))
        extra+=1
    print((m,n),"words",sum(P.values()),"dp %.1fs"%(t1-t0),"tests",240+extra,"fails",len(fails),fails[:2],"%.1fs"%(time.time()-t1),flush=True)
    tot_f+=len(fails)
pickle.dump(cache,open("F2cache.pkl","wb"))
print("TOTAL FAILS",tot_f)
