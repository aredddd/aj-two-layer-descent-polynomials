from cand import *
import itertools,sys
rng=random.Random(1)
vals=[-4,-2,-1,F(-1,2),0,F(1,2),1,2,4]
dirs=[]
for e in itertools.product(vals,repeat=3):
    nz=[x for x in e if x]
    if not nz: continue
    if next(x for x in e if x)<0: continue
    dirs.append(tuple(F(x) for x in e))
for (m,n) in SHAPES:
    K=base(m,n)
    good=[e for e in dirs if hyp_test(K,e,rng,trials=12) is None]
    good=[e for e in good if hyp_test(K,e,rng,trials=40) is None]
    print((m,n),len(good),[tuple(str(x) for x in e) for e in good][:40]); sys.stdout.flush()
