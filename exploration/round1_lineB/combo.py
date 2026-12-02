"""Task 2(c): random nonnegative combinations of the parts of the surviving refinements are real-rooted (exact Sturm)."""
import random, plfast
from fractions import Fraction as F
from mine import load,parts,STATS
from pl import real_rooted,padd
random.seed(99)
shapes=[(2,2),(3,3),(4,4),(5,5),(3,2),(2,3),(4,3),(3,4),(5,4),(4,5),(4,2),(2,4),(5,3),(3,5),(6,5),(5,6),(6,4),(4,6)]
for nm in ['first','last','befy1','aftX','aftY','befY','lastIsY','x1first','aftx1','xrunend','befX','nyrX']:
    idx=(STATS.index(nm),); fails=0; tot=0; ex=None
    for s in shapes:
        P=parts(load(*s),idx,0); ks=sorted(P,key=str)
        for _ in range(40):
            p=[0]
            for k in ks:
                c=random.choice([0,1,1,2,5,100,F(1,50)]) 
                p=padd(p,[c*v for v in P[k]])
            if any(p):
                tot+=1
                if not real_rooted(p): fails+=1; ex=ex or (s,)
    print(nm,'random nonneg combos: %d/%d fail'%(fails,tot),ex or '')
