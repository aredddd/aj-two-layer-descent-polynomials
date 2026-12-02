from cand import *
from biv import shiftL
import sys
rng=random.Random(99)
def pt(rng):
    mode=rng.randint(0,3)
    if mode==0: return [rq(rng,-6,6,16) for _ in range(3)]
    if mode==1: return [F(rng.randint(-50,50),rng.choice([1,3,50,700])) for _ in range(3)]
    if mode==2: return [F(rng.choice([-1,1])*rng.randint(1,9)**rng.randint(0,4),rng.randint(1,9)**rng.randint(0,3)) for _ in range(3)]
    return [F(rng.randint(-3,3)),F(rng.randint(-30,30),7),F(rng.randint(-300,300),11)]
for (m,n) in [(1,1),(1,2),(2,2),(2,3),(3,3),(3,4),(4,4),(2,5),(3,5),(4,5),(5,5),(2,1),(3,1),(3,2),(4,2),(4,3),(5,3),(5,4)]:
    q=shiftL(base(m,n,'A',True)); TR=1500 if m+n<=8 else 400
    cnt=0; first=None
    for i in range(TR):
        x=pt(rng)+[F(0)]
        if not rr_line(q,x,[F(0)]*3+[F(1)]):
            cnt+=1; first=first or x
    print((m,n),"Q4 r-rooted failures %d/%d"%(cnt,TR), "" if first is None else "first (s,t,b)=(%s,%s,%s)"%tuple(first[:3])); sys.stdout.flush()
