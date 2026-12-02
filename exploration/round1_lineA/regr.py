"""Random exact stability tests of regradings K^g(a,b,r)=sum_k g_k c_k(a,b) r^k of the Taylor expansion along (1,1,1)."""
from cand import *
from scan3 import taylor,G
import sys
rng=random.Random(21)
shapes=SHAPES+[(4,5),(5,5),(5,4),(5,3)]
res={}
for (m,n) in shapes:
    Tm=taylor(m,n); d=m+n-1
    gs=G(d); gs['1']=[F(1)]*(d+1)
    for nm,g in gs.items():
        K=regrade(Tm,g); fail=None
        for i in range(300 if m+n<=8 else 120):
            x=[rq(rng,-5,5) for _ in range(3)]
            if i%3==0: x=[F(rng.randint(-40,40),rng.choice([1,7,300])) for _ in range(3)]
            e=[F(1,rng.choice([1,2,3,50,1000]))*rq(rng,0,5)+F(1,997) for v in range(3)]
            if not rr_line(K,x,e): fail=(x,e); break
        res.setdefault(nm,{})[(m,n)]=fail
    print("done",(m,n),file=sys.stderr)
fs=lambda v:"("+",".join(str(z) for z in v)+")"
for nm,d in res.items():
    fl=[s for s in shapes if d[s] is not None]
    print(nm, "| stable on all %d shapes (no failure found)"%len(shapes) if not fl else "| FAILS on %s ; e.g. %s x=%s e=%s"%(fl,fl[0],fs(d[fl[0]][0]),fs(d[fl[0]][1])))
