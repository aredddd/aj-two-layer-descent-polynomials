import random, time
from core import *
rng=random.Random(77)
for (m,n) in [(7,7),(8,8),(8,5),(5,8),(9,9),(10,10),(3,10),(10,3)]:
    t0=time.time(); P=F2(m,n); t1=time.time()
    fails=stable_test(P,200,rng)
    print((m,n),"words",sum(P.values()),"dp %.1fs"%(t1-t0),"fails",len(fails),fails[:1],"%.1fs"%(time.time()-t1),flush=True)
