import random
from show import Phi
from core import *
rng=random.Random(31)
shapes=[(2,2),(3,2),(2,3),(3,3),(4,3),(3,4),(4,4),(5,4),(4,5),(5,5),(6,5),(5,6),(6,6)]
Ps={sh:Phi(*sh) for sh in shapes}
def fails(P,al,be,ga,trials=150):
    bad=0
    for _ in range(trials):
        A,B=rand_dir(rng,2)
        p=line_restrict(P,[A[0],al*A[0]+be*A[1]+ga,A[1]],[B[0],al*B[0]+be*B[1],B[1]])
        if len(p)>1:
            r,d=count_real_roots(p)
            if r!=d: bad+=1
    return bad
F=Fr
for (al,be,ga) in [(F(-1,10),1,0),(F(-1,100),1,0),(F(-1,100),0,0),(1,F(-1,10),0),(1,F(-1,100),0),(0,F(-1,100),0),
                   (1,1,-1),(1,1,1),(1,0,-1),(1,0,1),(0,1,-1),(0,1,1),(0,0,1),(0,0,-1),(1,0,F(1,10)),(0,1,F(1,10)),(1,0,-5),(0,1,-5),(3,2,-5)]:
    print("alpha=%s beta=%s gamma=%s:"%(al,be,ga),[fails(Ps[sh],F(al),F(be),F(ga)) for sh in shapes],flush=True)
