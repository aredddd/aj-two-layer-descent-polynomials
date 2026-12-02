import random, itertools
from full import *
rng=random.Random(11)
shapes=[(2,2),(3,2),(2,3),(3,3),(4,2),(2,4),(4,3),(3,4),(4,4),(5,4),(4,5),(5,3),(3,5)]
# e=(xxa,xxd,yx,xy,yya,yyd,first,last); variables (r,sigma,t)
starts={'none':((0,0,0),(0,0,0)),'yinf':((0,1,0),(0,0,1)),'xinf':((1,0,0),(0,0,0))}
ends={'none':((0,0,0),(0,0,0)),'x0':((1,0,0),(0,1,0)),'y0':((0,0,0),(0,0,1))}
def cone_test(P,trials):
    bad=0
    for _ in range(trials):
        c=rng.random()
        al=Fr(rng.randint(0,12),rng.randint(1,6)) if c<.8 else Fr(0)
        be=Fr(rng.randint(0,12),rng.randint(1,6)) if c>.2 else Fr(0)
        A,B=rand_dir(rng,2)
        A3=[A[0],al*A[0]+be*A[1],A[1]]; B3=[B[0],al*B[0]+be*B[1],B[1]]
        p=line_restrict(P,A3,B3)
        if len(p)>1:
            r,d=count_real_roots(p)
            if r!=d: bad+=1
    return bad
for sn,sv in starts.items():
    for en,ev in ends.items():
        res=[]
        for sh in shapes:
            def wt(e):
                a=sv[e[6]]; b=ev[e[7]]
                return (e[1]+a[0]+b[0], e[2]+a[1]+b[1], e[5]+a[2]+b[2])
            P=build(sh[0],sh[1],wt)
            full3=len(stable_test(P,120,rng)); cone=cone_test(P,250)
            res.append("%d/%d"%(cone,full3))
        print("start=%s end=%s  cone-fails/full3-fails:"%(sn,en)," ".join(res),flush=True)
