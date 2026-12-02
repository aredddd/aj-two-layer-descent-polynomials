import random
from core2 import *
rng=random.Random(5)
shapes=[(2,2),(3,2),(2,3),(3,3),(4,3),(3,4),(4,4),(5,4),(4,5),(5,5)]
G={}
for sh in shapes:
    g,_=G4(*sh); 
    P={}; Q={}
    for (a,b,c,e),v in g.items():
        P[(a,b,c)]=P.get((a,b,c),0)+v            # plain G(r,sigma,t)
        k=(a+(1-e),b+e,c); Q[k]=Q.get(k,0)+v      # Phi' = r F^x + sigma F^y (appended x_0)
    G[sh]=(P,Q)
print("== full 3-variable stability (r,sigma,t): #fails/300")
for sh in shapes[:7]:
    P,Q=G[sh]
    f1=stable_test(P,300,rng); f2=stable_test(Q,300,rng)
    print(sh,"G:",len(f1),"Phi':",len(f2), f1[:1], f2[:1],flush=True)
print("== slices sigma=alpha*r+beta*t : fails/200 for G | Phi'")
vals=[Fr(0),Fr(1,4),Fr(1,2),Fr(1),Fr(2),Fr(4)]
for al in vals:
    for be in vals:
        res=[]
        for sh in shapes:
            P,Q=G[sh]
            rows=[[1,0],[al,be],[0,1]]
            P2=subs_lin(P,rows); Q2=subs_lin(Q,rows)
            f1=stable_test(P2,200,rng) if P2 else []; f2=stable_test(Q2,200,rng) if Q2 else []
            res.append("%d|%d"%(len(f1),len(f2)))
        print("alpha=%s beta=%s :"%(al,be)," ".join(res),flush=True)
